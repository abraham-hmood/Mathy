#define _GNU_SOURCE
#include <discover/discover.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdarg.h>
#include <limits.h>
#include <math.h>

// ============================================================================
// Ordered constructors for non-commutative laws
// ============================================================================

Sym *discover_nmul(Sym *a, Sym *b)
{
    Sym **args = (Sym **) malloc(2 * sizeof(Sym *));
    args[0] = a;
    args[1] = b;
    return sym_func("*", args, 2);
}

Sym *discover_nadd(Sym *a, Sym *b)
{
    Sym **args = (Sym **) malloc(2 * sizeof(Sym *));
    args[0] = a;
    args[1] = b;
    return sym_func("+", args, 2);
}

Sym *discover_npow(Sym *base, Sym *exp)
{
    Sym **args = (Sym **) malloc(2 * sizeof(Sym *));
    args[0] = base;
    args[1] = exp;
    return sym_func("^", args, 2);
}

// ============================================================================
// Small string buffer
// ============================================================================

typedef struct
{
    char *p;
    size_t len, cap;
} Str;

static void str_init(Str *s)
{
    s->cap = 128;
    s->len = 0;
    s->p = (char *) malloc(s->cap);
    s->p[0] = '\0';
}

static void str_add(Str *s, const char *text)
{
    if (!text) return;
    size_t n = strlen(text);
    if (s->len + n + 1 > s->cap)
    {
        while (s->len + n + 1 > s->cap) s->cap *= 2;
        s->p = (char *) realloc(s->p, s->cap);
    }
    memcpy(s->p + s->len, text, n + 1);
    s->len += n;
}

static void str_addf(Str *s, const char *fmt, ...)
{
    char tmp[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(tmp, sizeof(tmp), fmt, ap);
    va_end(ap);
    str_add(s, tmp);
}

static char *str_take(Str *s)
{
    if (!s->p) return strdup("");
    return s->p;
}

// ============================================================================
// Discovery records
// ============================================================================

static Discovery *disc_new(const char *statement, bool holds, char *witness, const char *explanation)
{
    Discovery *d = (Discovery *) calloc(1, sizeof(Discovery));
    d->statement = strdup(statement ? statement : "");
    d->holds = holds;
    d->witness = witness;
    d->explanation = explanation ? strdup(explanation) : NULL;
    return d;
}

void discovery_free(Discovery *d)
{
    if (!d) return;
    free(d->statement);
    free(d->witness);
    free(d->explanation);
    free(d);
}

char *discovery_to_str(const Discovery *d)
{
    if (!d) return strdup("(no discovery)");
    Str s;
    str_init(&s);
    str_addf(&s, "%-40s over %s\n", d->statement ? d->statement : "",
             d->explanation ? d->explanation : "?");
    if (d->holds) str_add(&s, "  verdict: HOLDS (no counterexample found)\n");
    else
    {
        str_add(&s, "  verdict: FALSIFIED\n");
        if (d->witness) str_addf(&s, "  witness: %s\n", d->witness);
    }
    return str_take(&s);
}

// ============================================================================
// E-graph: union-find + hash-consed enodes + congruence closure
// ============================================================================

enum
{
    EG_LEAF_NUM = 0,
    EG_LEAF_VAR,
    EG_LEAF_OTHER,
    EG_ADD,
    EG_MUL,
    EG_POW,
    EG_FUNC,
    EG_REL
};

typedef struct
{
    int op;
    char *name;      // leaf text, or function/relation name
    int *ch;
    int nch;
    int cls;
    char *sig;
    Sym *leaf;       // EG_LEAF_OTHER payload (owned reference)
} ENode;

typedef struct
{
    ENode *nodes;
    size_t nnodes, capnodes;

    int *uf;
    size_t *usz;
    size_t ncls, capcls;

    int *table;      // node index + 1; 0 = empty
    size_t tcap;

    size_t node_limit;
    bool overflow;
} EGraph;

static void eg_init(EGraph *g, size_t node_limit)
{
    memset(g, 0, sizeof(*g));
    g->node_limit = node_limit ? node_limit : 4000;
    // Pre-allocate the whole arena: rewrite rules hold ENode* across eg_intern
    // calls, so the node array must never move.
    g->capnodes = g->node_limit + 16;
    g->nodes = (ENode *) calloc(g->capnodes, sizeof(ENode));
    g->capcls = 64;
    g->uf = (int *) malloc(g->capcls * sizeof(int));
    g->usz = (size_t *) malloc(g->capcls * sizeof(size_t));
    g->ncls = 0;
    g->tcap = 256;
    g->table = (int *) calloc(g->tcap, sizeof(int));
}

static void eg_free(EGraph *g)
{
    if (!g) return;
    for (size_t i = 0; i < g->nnodes; i++)
    {
        free(g->nodes[i].name);
        free(g->nodes[i].ch);
        free(g->nodes[i].sig);
        if (g->nodes[i].leaf) sym_free(g->nodes[i].leaf);
    }
    free(g->nodes);
    free(g->uf);
    free(g->usz);
    free(g->table);
    memset(g, 0, sizeof(*g));
}

static int eg_find(EGraph *g, int x)
{
    if (x < 0 || (size_t) x >= g->ncls) return x;
    int root = x;
    while (g->uf[root] != root) root = g->uf[root];
    while (g->uf[x] != x)
    {
        int next = g->uf[x];
        g->uf[x] = root;
        x = next;
    }
    return root;
}

static bool eg_union(EGraph *g, int a, int b)
{
    a = eg_find(g, a);
    b = eg_find(g, b);
    if (a == b) return false;
    if (g->usz[a] < g->usz[b]) { int t = a; a = b; b = t; }
    g->uf[b] = a;
    g->usz[a] += g->usz[b];
    return true;
}

static int eg_new_class(EGraph *g)
{
    if (g->ncls >= g->capcls)
    {
        g->capcls *= 2;
        g->uf = (int *) realloc(g->uf, g->capcls * sizeof(int));
        g->usz = (size_t *) realloc(g->usz, g->capcls * sizeof(size_t));
    }
    int id = (int) g->ncls++;
    g->uf[id] = id;
    g->usz[id] = 1;
    return id;
}

static void eg_build_sig(char *buf, size_t cap, int op, const char *name, const int *ch, int nch)
{
    size_t len = 0;
    len += (size_t) snprintf(buf + len, cap - len, "%d:%s", op, name ? name : "");
    for (int i = 0; i < nch && len + 16 < cap; i++)
        len += (size_t) snprintf(buf + len, cap - len, "|%d", ch[i]);
    if (len + 8 < cap) snprintf(buf + len, cap - len, "|.");
}

static uint64_t eg_hash(const char *s)
{
    uint64_t h = 1469598103934665603ULL;
    while (*s)
    {
        h ^= (unsigned char) *s++;
        h *= 1099511628211ULL;
    }
    return h;
}

static void eg_rehash(EGraph *g)
{
    size_t cap = 256;
    while (cap < g->nnodes * 2 + 16) cap *= 2;
    free(g->table);
    g->table = (int *) calloc(cap, sizeof(int));
    g->tcap = cap;
    for (size_t i = 0; i < g->nnodes; i++)
    {
        if (!g->nodes[i].sig) continue;
        uint64_t h = eg_hash(g->nodes[i].sig);
        size_t slot = (size_t) (h & (g->tcap - 1));
        while (g->table[slot]) slot = (slot + 1) & (g->tcap - 1);
        g->table[slot] = (int) i + 1;
    }
}

static int eg_add_node(EGraph *g, int op, const char *name, const int *ch, int nch, const char *sig)
{
    if (g->nnodes >= g->node_limit)
    {
        g->overflow = true;
        return -1;
    }
    if (g->nnodes >= g->capnodes)
    {
        g->capnodes *= 2;
        g->nodes = (ENode *) realloc(g->nodes, g->capnodes * sizeof(ENode));
        memset(g->nodes + g->nnodes, 0, (g->capnodes - g->nnodes) * sizeof(ENode));
    }
    ENode *e = &g->nodes[g->nnodes];
    e->op = op;
    e->name = name ? strdup(name) : NULL;
    e->nch = nch;
    if (nch > 0)
    {
        e->ch = (int *) malloc((size_t) nch * sizeof(int));
        memcpy(e->ch, ch, (size_t) nch * sizeof(int));
    }
    e->cls = eg_new_class(g);
    e->sig = sig ? strdup(sig) : NULL;
    e->leaf = NULL;
    return (int) g->nnodes++;
}

// Commutative operations hash-cons with sorted children, so associativity and
// commutativity of +/* converge on one canonical node.
static void eg_sort_children(int op, int *ch, int n)
{
    if (op != EG_ADD && op != EG_MUL) return;
    for (int i = 1; i < n; i++)
    {
        int key = ch[i];
        int j = i;
        while (j > 0 && ch[j - 1] > key)
        {
            ch[j] = ch[j - 1];
            j--;
        }
        ch[j] = key;
    }
}

static int eg_intern(EGraph *g, int op, const char *name, const int *ch, int nch)
{
    int canon[16];
    int n = nch > 16 ? 16 : nch;
    for (int i = 0; i < n; i++) canon[i] = eg_find(g, ch[i]);
    eg_sort_children(op, canon, n);

    char sig[2048];
    eg_build_sig(sig, sizeof(sig), op, name, canon, n);

    if ((g->nnodes + 1) * 2 > g->tcap) eg_rehash(g);

    uint64_t h = eg_hash(sig);
    size_t slot = (size_t) (h & (g->tcap - 1));
    while (g->table[slot])
    {
        ENode *e = &g->nodes[g->table[slot] - 1];
        if (e->sig && strcmp(e->sig, sig) == 0) return eg_find(g, e->cls);
        slot = (slot + 1) & (g->tcap - 1);
    }

    int idx = eg_add_node(g, op, name, canon, n, sig);
    if (idx < 0) return -1;
    g->table[slot] = idx + 1;
    return eg_find(g, g->nodes[idx].cls);
}

static int eg_add_sym(EGraph *g, const Sym *s)
{
    if (!s) return -1;
    switch (s->kind)
    {
        case SYM_NUM:
        {
            char *txt = ex_to_str(s->num);
            int id = eg_intern(g, EG_LEAF_NUM, txt, NULL, 0);
            free(txt);
            return id;
        }
        case SYM_VAR:
            return eg_intern(g, EG_LEAF_VAR, s->name, NULL, 0);

        case SYM_ADD:
        case SYM_MUL:
        {
            int op = s->kind == SYM_ADD ? EG_ADD : EG_MUL;
            int ch[16];
            int n = (int) (s->nargs > 16 ? 16 : s->nargs);
            for (int i = 0; i < n; i++) ch[i] = eg_add_sym(g, s->args[i]);
            return eg_intern(g, op, "", ch, n);
        }
        case SYM_POW:
        {
            int ch[2];
            ch[0] = eg_add_sym(g, s->args[0]);
            ch[1] = eg_add_sym(g, s->args[1]);
            return eg_intern(g, EG_POW, "", ch, 2);
        }
        case SYM_FUNC:
        {
            if (strcmp(s->name, "+") == 0 || strcmp(s->name, "^") == 0)
            {
                int op = strcmp(s->name, "+") == 0 ? EG_ADD : EG_POW;
                int ch[16];
                int n = (int) (s->nargs > 16 ? 16 : s->nargs);
                for (int i = 0; i < n; i++) ch[i] = eg_add_sym(g, s->args[i]);
                return eg_intern(g, op, "", ch, n);
            }
            int ch[16];
            int n = (int) (s->nargs > 16 ? 16 : s->nargs);
            for (int i = 0; i < n; i++) ch[i] = eg_add_sym(g, s->args[i]);
            return eg_intern(g, EG_FUNC, s->name, ch, n);
        }
        case SYM_REL:
        {
            int ch[2];
            ch[0] = eg_add_sym(g, s->args[0]);
            ch[1] = eg_add_sym(g, s->args[1]);
            return eg_intern(g, EG_REL, s->name, ch, 2);
        }
        default:
        {
            char *txt = sym_to_str(s);
            int id = eg_intern(g, EG_LEAF_OTHER, txt, NULL, 0);
            if (id >= 0)
            {
                // Attach the original expression to the leaf for extraction.
                char sig[2048];
                eg_build_sig(sig, sizeof(sig), EG_LEAF_OTHER, txt, NULL, 0);
                uint64_t h = eg_hash(sig);
                size_t slot = (size_t) (h & (g->tcap - 1));
                while (g->table[slot])
                {
                    ENode *e = &g->nodes[g->table[slot] - 1];
                    if (e->sig && strcmp(e->sig, sig) == 0)
                    {
                        if (!e->leaf) e->leaf = sym_ref((Sym *) s);
                        break;
                    }
                    slot = (slot + 1) & (g->tcap - 1);
                }
            }
            free(txt);
            return id;
        }
    }
}

// Congruence closure: recompute signatures, merge equal enodes.
static void eg_rebuild(EGraph *g)
{
    for (int iter = 0; iter < 12; iter++)
    {
        free(g->table);
        g->tcap = 256;
        while (g->tcap < g->nnodes * 2 + 16) g->tcap *= 2;
        g->table = (int *) calloc(g->tcap, sizeof(int));

        bool changed = false;
        for (size_t i = 0; i < g->nnodes; i++)
        {
            ENode *e = &g->nodes[i];
            for (int j = 0; j < e->nch; j++) e->ch[j] = eg_find(g, e->ch[j]);
            eg_sort_children(e->op, e->ch, e->nch);
            e->cls = eg_find(g, e->cls);

            char sig[2048];
            eg_build_sig(sig, sizeof(sig), e->op, e->name, e->ch, e->nch);
            if (!e->sig || strcmp(e->sig, sig) != 0)
            {
                free(e->sig);
                e->sig = strdup(sig);
            }

            uint64_t h = eg_hash(sig);
            size_t slot = (size_t) (h & (g->tcap - 1));
            bool placed = false;
            while (g->table[slot])
            {
                ENode *other = &g->nodes[g->table[slot] - 1];
                if (other->sig && strcmp(other->sig, sig) == 0)
                {
                    if (eg_union(g, e->cls, other->cls)) changed = true;
                    placed = true;
                    break;
                }
                slot = (slot + 1) & (g->tcap - 1);
            }
            if (!placed) g->table[slot] = (int) i + 1;
        }
        if (!changed) break;
    }
}

static bool eg_is_leaf_num(const EGraph *g, int cls, const char *text)
{
    for (size_t i = 0; i < g->nnodes; i++)
    {
        const ENode *e = &g->nodes[i];
        if (e->op == EG_LEAF_NUM && strcmp(e->name ? e->name : "", text) == 0)
            return e->cls == cls;
    }
    return false;
}

static ENode *eg_member(EGraph *g, int cls, int op)
{
    for (size_t i = 0; i < g->nnodes; i++)
    {
        ENode *e = &g->nodes[i];
        if (e->op == op && eg_find(g, e->cls) == cls) return e;
    }
    return NULL;
}

static ENode *eg_member_func(EGraph *g, int cls, const char *name)
{
    for (size_t i = 0; i < g->nnodes; i++)
    {
        ENode *e = &g->nodes[i];
        if (e->op == EG_FUNC && e->name && strcmp(e->name, name) == 0 &&
            eg_find(g, e->cls) == cls) return e;
    }
    return NULL;
}

// Extract a canonical-ish expression from an e-class.
static Sym *eg_extract_rec(EGraph *g, int cls, int depth)
{
    if (depth > 24) return sym_int(0);
    cls = eg_find(g, cls);

    ENode *best = NULL;
    int best_rank = 100, best_children = 1000;
    for (size_t i = 0; i < g->nnodes; i++)
    {
        ENode *e = &g->nodes[i];
        if (eg_find(g, e->cls) != cls) continue;
        int rank = e->op;
        if (rank < best_rank || (rank == best_rank && e->nch < best_children))
        {
            best = e;
            best_rank = rank;
            best_children = e->nch;
        }
    }
    if (!best) return sym_int(0);

    switch (best->op)
    {
        case EG_LEAF_NUM: return sym_num(ex_from_str(best->name ? best->name : "0"));
        case EG_LEAF_VAR: return sym_var(best->name ? best->name : "?");
        case EG_LEAF_OTHER: return best->leaf ? sym_ref(best->leaf) : sym_int(0);
        case EG_ADD:
        case EG_MUL:
        {
            Sym **args = (Sym **) malloc((best->nch ? (size_t) best->nch : 1) * sizeof(Sym *));
            for (int i = 0; i < best->nch; i++) args[i] = eg_extract_rec(g, best->ch[i], depth + 1);
            Sym *r = best->op == EG_ADD ? sym_add_n(args, (size_t) best->nch)
                                        : sym_mul_n(args, (size_t) best->nch);
            free(args);
            return r;
        }
        case EG_POW:
            return sym_pow(eg_extract_rec(g, best->nch > 0 ? best->ch[0] : cls, depth + 1),
                           eg_extract_rec(g, best->nch > 1 ? best->ch[1] : cls, depth + 1));
        case EG_FUNC:
        {
            Sym **args = (Sym **) malloc((best->nch ? (size_t) best->nch : 1) * sizeof(Sym *));
            for (int i = 0; i < best->nch; i++) args[i] = eg_extract_rec(g, best->ch[i], depth + 1);
            return sym_func(best->name ? best->name : "f", args, (size_t) best->nch);
        }
        case EG_REL:
            return sym_rel(best->name ? best->name : "=",
                           eg_extract_rec(g, best->ch[0], depth + 1),
                           eg_extract_rec(g, best->ch[1], depth + 1));
        default:
            break;
    }
    return sym_int(0);
}

static Sym *eg_extract(EGraph *g, int cls)
{
    return eg_extract_rec(g, cls, 0);
}

// ---------------------------------------------------------------------------
// Rewrite rules
// ---------------------------------------------------------------------------

static bool eg_rule_identities(EGraph *g)
{
    bool changed = false;
    size_t limit = g->nnodes;
    for (size_t i = 0; i < limit; i++)
    {
        ENode *e = &g->nodes[i];
        int cls = eg_find(g, e->cls);
        if ((e->op == EG_ADD || e->op == EG_MUL) && e->nch >= 2)
        {
            const char *neutral = e->op == EG_ADD ? "0" : "1";
            bool has_neutral = false;
            int nkeep = 0;
            for (int j = 0; j < e->nch; j++)
            {
                if (eg_is_leaf_num(g, eg_find(g, e->ch[j]), neutral)) has_neutral = true;
                else nkeep++;
            }
            if (has_neutral && nkeep > 0)
            {
                int keep[16];
                int k = 0;
                for (int j = 0; j < e->nch && k < 16; j++)
                    if (!eg_is_leaf_num(g, eg_find(g, e->ch[j]), neutral)) keep[k++] = e->ch[j];
                int rebuilt = k == 1 ? keep[0] : eg_intern(g, e->op, "", keep, k);
                if (rebuilt >= 0 && eg_union(g, cls, rebuilt)) changed = true;
            }
            if (e->op == EG_MUL)
            {
                for (int j = 0; j < e->nch; j++)
                {
                    if (eg_is_leaf_num(g, eg_find(g, e->ch[j]), "0"))
                    {
                        int zero = eg_intern(g, EG_LEAF_NUM, "0", NULL, 0);
                        if (zero >= 0 && eg_union(g, cls, zero)) changed = true;
                        break;
                    }
                }
            }
        }
    }
    return changed;
}

static bool eg_rule_commutativity(EGraph *g)
{
    bool changed = false;
    size_t limit = g->nnodes;
    for (size_t i = 0; i < limit; i++)
    {
        ENode *e = &g->nodes[i];
        if ((e->op != EG_ADD && e->op != EG_MUL) || e->nch != 2) continue;
        int ch[2] = { e->ch[1], e->ch[0] };
        int other = eg_intern(g, e->op, "", ch, 2);
        if (other >= 0 && eg_union(g, eg_find(g, e->cls), other)) changed = true;
    }
    return changed;
}

static bool eg_rule_associativity(EGraph *g)
{
    bool changed = false;
    size_t limit = g->nnodes;
    for (size_t i = 0; i < limit; i++)
    {
        ENode *e = &g->nodes[i];
        if ((e->op != EG_ADD && e->op != EG_MUL) || e->nch < 2) continue;
        for (int j = 0; j < e->nch; j++)
        {
            ENode *inner = eg_member(g, eg_find(g, e->ch[j]), e->op);
            if (!inner || inner == e) continue;
            int buf[16];
            int n = 0;
            for (int k = 0; k < e->nch && n < 16; k++)
                if (k != j) buf[n++] = e->ch[k];
            for (int k = 0; k < inner->nch && n < 16; k++) buf[n++] = inner->ch[k];
            if (n < 2) continue;
            int self = eg_find(g, e->cls);
            int other = eg_intern(g, e->op, "", buf, n);
            if (other >= 0 && eg_union(g, self, other)) changed = true;
        }
    }
    return changed;
}

static bool eg_rule_distributivity(EGraph *g)
{
    bool changed = false;
    size_t limit = g->nnodes;
    for (size_t i = 0; i < limit; i++)
    {
        ENode *e = &g->nodes[i];
        if (e->op != EG_MUL || e->nch < 2) continue;
        for (int j = 0; j < e->nch; j++)
        {
            ENode *sum = eg_member(g, eg_find(g, e->ch[j]), EG_ADD);
            if (!sum) continue;
            int terms[16];
            int nt = 0;
            for (int k = 0; k < sum->nch && nt < 16; k++)
            {
                int factors[16];
                int nf = 0;
                for (int m = 0; m < e->nch && nf < 16; m++)
                    if (m != j) factors[nf++] = e->ch[m];
                factors[nf++] = sum->ch[k];
                int prod = eg_intern(g, EG_MUL, "", factors, nf);
                if (prod >= 0) terms[nt++] = prod;
            }
            if (nt < 2) continue;
            int other = eg_intern(g, EG_ADD, "", terms, nt);
            if (other >= 0 && eg_union(g, eg_find(g, e->cls), other)) changed = true;
        }
    }
    return changed;
}

static bool eg_rule_powers(EGraph *g)
{
    bool changed = false;
    size_t limit = g->nnodes;
    for (size_t i = 0; i < limit; i++)
    {
        ENode *e = &g->nodes[i];
        if (e->op != EG_POW || e->nch != 2) continue;
        int base = e->ch[0], exp = e->ch[1];
        if (eg_is_leaf_num(g, eg_find(g, exp), "0"))
        {
            int one = eg_intern(g, EG_LEAF_NUM, "1", NULL, 0);
            if (one >= 0 && eg_union(g, eg_find(g, e->cls), one)) changed = true;
        }
        if (eg_is_leaf_num(g, eg_find(g, exp), "1"))
        {
            if (eg_union(g, eg_find(g, e->cls), eg_find(g, base))) changed = true;
        }
        ENode *inner = eg_member(g, eg_find(g, base), EG_POW);
        if (inner && inner->nch == 2)
        {
            ENode *e1 = NULL, *e2 = NULL;
            for (size_t k = 0; k < g->nnodes; k++)
            {
                ENode *cand = &g->nodes[k];
                if (cand->op != EG_LEAF_NUM) continue;
                if (eg_find(g, cand->cls) == eg_find(g, inner->ch[1])) e1 = cand;
                if (eg_find(g, cand->cls) == eg_find(g, exp)) e2 = cand;
            }
            if (e1 && e2)
            {
                long a = strtol(e1->name, NULL, 10);
                long b = strtol(e2->name, NULL, 10);
                char buf[64];
                snprintf(buf, sizeof(buf), "%ld", a * b);
                int newexp = eg_intern(g, EG_LEAF_NUM, buf, NULL, 0);
                int ch[2] = { inner->ch[0], newexp };
                if (newexp >= 0)
                {
                    int other = eg_intern(g, EG_POW, "", ch, 2);
                    if (other >= 0 && eg_union(g, eg_find(g, e->cls), other)) changed = true;
                }
            }
        }
    }
    return changed;
}

static bool eg_rule_boolean(EGraph *g)
{
    bool changed = false;
    size_t limit = g->nnodes;
    for (size_t i = 0; i < limit; i++)
    {
        ENode *e = &g->nodes[i];
        if (e->op != EG_FUNC || !e->name) continue;
        int cls = eg_find(g, e->cls);
        if (strcmp(e->name, "not") == 0 && e->nch == 1)
        {
            ENode *inner = eg_member_func(g, eg_find(g, e->ch[0]), "not");
            if (inner && inner->nch == 1)
                if (eg_union(g, cls, eg_find(g, inner->ch[0]))) changed = true;
        }
        if ((strcmp(e->name, "and") == 0 || strcmp(e->name, "or") == 0) && e->nch == 2)
        {
            if (eg_find(g, e->ch[0]) == eg_find(g, e->ch[1]))
                if (eg_union(g, cls, eg_find(g, e->ch[0]))) changed = true;

            const char *dual = strcmp(e->name, "and") == 0 ? "or" : "and";
            for (int j = 0; j < 2; j++)
            {
                ENode *inner = eg_member_func(g, eg_find(g, e->ch[j]), dual);
                if (!inner || inner->nch != 2) continue;
                int other = eg_find(g, e->ch[1 - j]);
                if (eg_find(g, inner->ch[0]) == other || eg_find(g, inner->ch[1]) == other)
                    if (eg_union(g, cls, other)) changed = true;
            }
        }
    }
    return changed;
}

// Use the CAS normaliser as an extra, strong rewrite rule.
static bool eg_rule_normalise(EGraph *g)
{
    bool changed = false;
    size_t limit = g->nnodes;
    if (limit > 400) limit = 400;
    for (size_t i = 0; i < limit; i++)
    {
        ENode *e = &g->nodes[i];
        int cls = eg_find(g, e->cls);
        Sym *s = eg_extract(g, cls);
        Sym *n = sym_simplify(s);
        if (!sym_struct_eq(s, n))
        {
            int nc = eg_add_sym(g, n);
            if (nc >= 0 && eg_union(g, cls, nc)) changed = true;
        }
        sym_free(s);
        sym_free(n);
    }
    return changed;
}

static void eg_saturate(EGraph *g, int iterations)
{
    if (iterations < 1) iterations = 1;
    if (iterations > 12) iterations = 12;
    for (int it = 0; it < iterations && !g->overflow; it++)
    {
        bool changed = false;
        changed |= eg_rule_identities(g);
        changed |= eg_rule_commutativity(g);
        changed |= eg_rule_associativity(g);
        changed |= eg_rule_distributivity(g);
        changed |= eg_rule_powers(g);
        changed |= eg_rule_boolean(g);
        changed |= eg_rule_normalise(g);
        eg_rebuild(g);
        if (!changed) break;
    }
    eg_rebuild(g);
}

// ============================================================================
// discover_saturate
// ============================================================================

Sym *discover_saturate(const Sym **exprs, size_t n, int depth)
{
    Sym **out = (Sym **) malloc((n * n + n + 1) * sizeof(Sym *));
    size_t nout = 0;
    if (!exprs || n == 0)
    {
        free(out);
        return sym_list(NULL, 0);
    }

    EGraph g;
    eg_init(&g, 4000);

    int *cls = (int *) malloc(n * sizeof(int));
    for (size_t i = 0; i < n; i++) cls[i] = eg_add_sym(&g, exprs[i]);
    eg_rebuild(&g);
    eg_saturate(&g, depth);

    for (size_t i = 0; i < n; i++)
    {
        for (size_t j = i + 1; j < n; j++)
        {
            if (cls[i] < 0 || cls[j] < 0) continue;
            if (eg_find(&g, cls[i]) != eg_find(&g, cls[j])) continue;
            if (sym_struct_eq(exprs[i], exprs[j])) continue;

            // Deduplicate already-reported pairs.
            bool dup = false;
            for (size_t k = 0; k < nout; k++)
            {
                if (sym_struct_eq(out[k]->args[0], exprs[i]) &&
                    sym_struct_eq(out[k]->args[1], exprs[j]))
                {
                    dup = true;
                    break;
                }
            }
            if (dup) continue;
            out[nout++] = sym_rel("=", sym_ref((Sym *) exprs[i]), sym_ref((Sym *) exprs[j]));
        }
    }

    free(cls);
    eg_free(&g);

    // sym_list takes ownership of the items array.
    Sym *r = sym_list(out, nout);
    return r;
}

// ============================================================================
// Exact rational evaluator (used by counterexample search and relation mining)
// ============================================================================

static int var_index(const char *const *vars, size_t nv, const char *name)
{
    if (!name) return -1;
    for (size_t i = 0; i < nv; i++)
        if (vars[i] && strcmp(vars[i], name) == 0) return (int) i;
    return -1;
}

static bool sym_int_exponent(const Sym *e, int64_t *out)
{
    if (!e || e->kind != SYM_NUM) return false;
    BigRat *q = ex_to_q(e->num);
    if (!q) return false;
    if (!bi_is_one(q->den)) { bq_free(q); return false; }
    bool ok = false;
    int64_t v = bi_to_i64(q->num, &ok);
    bq_free(q);
    if (ok) *out = v;
    return ok;
}

static bool eval_q_expr(const Sym *e, const char *const *vars, BigRat *const *asg,
                        size_t nv, BigRat **out)
{
    if (!e) return false;
    switch (e->kind)
    {
        case SYM_NUM:
        {
            BigRat *q = ex_to_q(e->num);
            if (!q) return false;
            *out = q;
            return true;
        }
        case SYM_VAR:
        {
            int idx = var_index(vars, nv, e->name);
            if (idx < 0 || !asg[idx]) return false;
            *out = bq_copy(asg[idx]);
            return true;
        }
        case SYM_ADD:
        case SYM_MUL:
        {
            BigRat *acc = e->kind == SYM_ADD ? bq_from_i64(0, 1) : bq_from_i64(1, 1);
            for (size_t i = 0; i < e->nargs; i++)
            {
                BigRat *v = NULL;
                if (!eval_q_expr(e->args[i], vars, asg, nv, &v))
                {
                    bq_free(acc);
                    return false;
                }
                BigRat *t = e->kind == SYM_ADD ? bq_add(acc, v) : bq_mul(acc, v);
                bq_free(acc);
                bq_free(v);
                acc = t;
            }
            *out = acc;
            return true;
        }
        case SYM_POW:
        {
            BigRat *base = NULL;
            int64_t ex = 0;
            if (!eval_q_expr(e->args[0], vars, asg, nv, &base)) return false;
            if (!sym_int_exponent(e->args[1], &ex))
            {
                bq_free(base);
                return false;
            }
            bool ok = false;
            BigRat *r = bq_pow_i64(base, ex, &ok);
            bq_free(base);
            if (!ok || !r) return false;
            *out = r;
            return true;
        }
        case SYM_FUNC:
        {
            if (e->nargs == 1 && strcmp(e->name, "neg") == 0)
            {
                BigRat *v = NULL;
                if (!eval_q_expr(e->args[0], vars, asg, nv, &v)) return false;
                *out = bq_neg(v);
                bq_free(v);
                return true;
            }
            if (e->nargs == 2 && (strcmp(e->name, "+") == 0 || strcmp(e->name, "*") == 0))
            {
                BigRat *a = NULL, *b = NULL;
                if (!eval_q_expr(e->args[0], vars, asg, nv, &a)) return false;
                if (!eval_q_expr(e->args[1], vars, asg, nv, &b)) { bq_free(a); return false; }
                *out = strcmp(e->name, "+") == 0 ? bq_add(a, b) : bq_mul(a, b);
                bq_free(a);
                bq_free(b);
                return true;
            }
            if (e->nargs == 2 && strcmp(e->name, "^") == 0)
            {
                BigRat *base = NULL;
                int64_t ex = 0;
                if (!eval_q_expr(e->args[0], vars, asg, nv, &base)) return false;
                if (!sym_int_exponent(e->args[1], &ex))
                {
                    bq_free(base);
                    return false;
                }
                bool ok = false;
                BigRat *r = bq_pow_i64(base, ex, &ok);
                bq_free(base);
                if (!ok || !r) return false;
                *out = r;
                return true;
            }
            return false;
        }
        default:
            return false;
    }
}

// ============================================================================
// Modular evaluator (Z_n, F_p)
// ============================================================================

static long mod_norm(long a, long m)
{
    long r = a % m;
    return r < 0 ? r + m : r;
}

static long mod_inv(long a, long m)
{
    long t = 0, newt = 1;
    long r = m, newr = mod_norm(a, m);
    while (newr != 0)
    {
        long q = r / newr;
        long tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (r != 1) return -1;
    return mod_norm(t, m);
}

static long mod_pow(long b, long e, long m)
{
    long r = 1 % m;
    b = mod_norm(b, m);
    while (e > 0)
    {
        if (e & 1) r = (long) (((__int128) r * b) % m);
        b = (long) (((__int128) b * b) % m);
        e >>= 1;
    }
    return r;
}

static bool eval_mod_expr(const Sym *e, const char *const *vars, const long *asg,
                          size_t nv, long mod, long *out)
{
    if (!e) return false;
    switch (e->kind)
    {
        case SYM_NUM:
        {
            BigRat *q = ex_to_q(e->num);
            if (!q) return false;
            bool ok = false;
            int64_t v = bi_to_i64(q->num, &ok);
            int64_t d = bi_to_i64(q->den, &ok);
            bq_free(q);
            if (!ok || d == 0) return false;
            long den = mod_inv(mod_norm((long) d, mod), mod);
            if (den < 0) return false;
            *out = mod_norm((long) (((__int128) v * den) % mod), mod);
            return true;
        }
        case SYM_VAR:
        {
            int idx = var_index(vars, nv, e->name);
            if (idx < 0) return false;
            *out = mod_norm(asg[idx], mod);
            return true;
        }
        case SYM_ADD:
        case SYM_MUL:
        {
            long acc = e->kind == SYM_ADD ? 0 : 1;
            for (size_t i = 0; i < e->nargs; i++)
            {
                long v = 0;
                if (!eval_mod_expr(e->args[i], vars, asg, nv, mod, &v)) return false;
                acc = e->kind == SYM_ADD
                    ? (long) (((__int128) acc + v) % mod)
                    : (long) (((__int128) acc * v) % mod);
            }
            *out = mod_norm(acc, mod);
            return true;
        }
        case SYM_POW:
        {
            long base = 0;
            int64_t ex = 0;
            if (!eval_mod_expr(e->args[0], vars, asg, nv, mod, &base)) return false;
            if (!sym_int_exponent(e->args[1], &ex)) return false;
            if (ex < 0)
            {
                long inv = mod_inv(base, mod);
                if (inv < 0) return false;
                base = inv;
                ex = -ex;
            }
            *out = mod_pow(base, (long) ex, mod);
            return true;
        }
        case SYM_FUNC:
        {
            if (e->nargs == 1 && strcmp(e->name, "neg") == 0)
            {
                long v = 0;
                if (!eval_mod_expr(e->args[0], vars, asg, nv, mod, &v)) return false;
                *out = mod_norm(-v, mod);
                return true;
            }
            if (e->nargs == 2 && (strcmp(e->name, "+") == 0 || strcmp(e->name, "*") == 0))
            {
                long a = 0, b = 0;
                if (!eval_mod_expr(e->args[0], vars, asg, nv, mod, &a)) return false;
                if (!eval_mod_expr(e->args[1], vars, asg, nv, mod, &b)) return false;
                *out = strcmp(e->name, "+") == 0
                    ? mod_norm(a + b, mod)
                    : (long) (((__int128) a * b) % mod);
                return true;
            }
            if (e->nargs == 2 && strcmp(e->name, "^") == 0)
            {
                long base = 0;
                int64_t ex = 0;
                if (!eval_mod_expr(e->args[0], vars, asg, nv, mod, &base)) return false;
                if (!sym_int_exponent(e->args[1], &ex)) return false;
                if (ex < 0)
                {
                    long inv = mod_inv(base, mod);
                    if (inv < 0) return false;
                    base = inv;
                    ex = -ex;
                }
                *out = mod_pow(base, (long) ex, mod);
                return true;
            }
            return false;
        }
        default:
            return false;
    }
}

// ============================================================================
// Permutation evaluator (S_n)
// ============================================================================

static bool eval_perm_expr(const Sym *e, const char *const *vars, PermElem *const *asg,
                           size_t nv, size_t n, PermElem **out)
{
    if (!e) return false;
    switch (e->kind)
    {
        case SYM_NUM:
        {
            bool ok = false;
            int64_t v = sym_to_i64(e, &ok);
            if (!ok || v != 1) return false;
            *out = perm_identity(n);
            return true;
        }
        case SYM_VAR:
        {
            int idx = var_index(vars, nv, e->name);
            if (idx < 0 || !asg[idx]) return false;
            *out = perm_from_array(n, asg[idx]->perm);
            return true;
        }
        case SYM_MUL:
        case SYM_FUNC:
        {
            bool ordered = e->kind == SYM_MUL || (strcmp(e->name, "*") == 0);
            if (!ordered) return false;
            PermElem *acc = perm_identity(n);
            for (size_t i = 0; i < e->nargs; i++)
            {
                PermElem *v = NULL;
                if (!eval_perm_expr(e->args[i], vars, asg, nv, n, &v))
                {
                    perm_free(acc);
                    return false;
                }
                PermElem *t = perm_compose(acc, v);
                perm_free(acc);
                perm_free(v);
                acc = t;
            }
            *out = acc;
            return true;
        }
        case SYM_POW:
        {
            PermElem *base = NULL;
            int64_t ex = 0;
            if (!eval_perm_expr(e->args[0], vars, asg, nv, n, &base)) return false;
            if (!sym_int_exponent(e->args[1], &ex))
            {
                perm_free(base);
                return false;
            }
            bool inverse = ex < 0;
            if (inverse) ex = -ex;
            if (inverse)
            {
                PermElem *inv = perm_inverse(base);
                perm_free(base);
                base = inv;
            }
            PermElem *acc = perm_identity(n);
            for (int64_t k = 0; k < ex; k++)
            {
                PermElem *t = perm_compose(acc, base);
                perm_free(acc);
                acc = t;
            }
            perm_free(base);
            *out = acc;
            return true;
        }
        default:
            return false;
    }
}

// ============================================================================
// 2x2 matrix evaluator over F_p
// ============================================================================

typedef struct { long m[2][2]; } Mat2;

static Mat2 mat2_zero(void) { Mat2 r; memset(&r, 0, sizeof(r)); return r; }
static Mat2 mat2_identity(void) { Mat2 r = mat2_zero(); r.m[0][0] = r.m[1][1] = 1; return r; }

static Mat2 mat2_add(Mat2 a, Mat2 b, long p)
{
    Mat2 r;
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            r.m[i][j] = mod_norm(a.m[i][j] + b.m[i][j], p);
    return r;
}

static Mat2 mat2_mul(Mat2 a, Mat2 b, long p)
{
    Mat2 r = mat2_zero();
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
        {
            long s = 0;
            for (int k = 0; k < 2; k++)
                s = (long) (((__int128) s + (__int128) a.m[i][k] * b.m[k][j]) % p);
            r.m[i][j] = mod_norm(s, p);
        }
    return r;
}

static bool mat2_inv(Mat2 a, long p, Mat2 *out)
{
    long det = mod_norm((long) (((__int128) a.m[0][0] * a.m[1][1] -
                                 (__int128) a.m[0][1] * a.m[1][0]) % p), p);
    long inv = mod_inv(det, p);
    if (inv < 0) return false;
    Mat2 r;
    r.m[0][0] = (long) (((__int128) a.m[1][1] * inv) % p);
    r.m[1][1] = (long) (((__int128) a.m[0][0] * inv) % p);
    r.m[0][1] = mod_norm((long) (((__int128) -a.m[0][1] * inv) % p), p);
    r.m[1][0] = mod_norm((long) (((__int128) -a.m[1][0] * inv) % p), p);
    *out = r;
    return true;
}

static bool eval_mat_expr(const Sym *e, const char *const *vars, const Mat2 *asg,
                          size_t nv, long p, Mat2 *out)
{
    if (!e) return false;
    switch (e->kind)
    {
        case SYM_NUM:
        {
            BigRat *q = ex_to_q(e->num);
            if (!q) return false;
            bool ok = false;
            int64_t v = bi_to_i64(q->num, &ok);
            bq_free(q);
            if (!ok) return false;
            Mat2 r = mat2_identity();
            for (int i = 0; i < 2; i++)
                for (int j = 0; j < 2; j++)
                    r.m[i][j] = mod_norm((long) (((__int128) r.m[i][j] * v) % p), p);
            *out = r;
            return true;
        }
        case SYM_VAR:
        {
            int idx = var_index(vars, nv, e->name);
            if (idx < 0) return false;
            *out = asg[idx];
            return true;
        }
        case SYM_ADD:
        case SYM_MUL:
        {
            Mat2 acc = e->kind == SYM_ADD ? mat2_zero() : mat2_identity();
            for (size_t i = 0; i < e->nargs; i++)
            {
                Mat2 v;
                if (!eval_mat_expr(e->args[i], vars, asg, nv, p, &v)) return false;
                acc = e->kind == SYM_ADD ? mat2_add(acc, v, p) : mat2_mul(acc, v, p);
            }
            *out = acc;
            return true;
        }
        case SYM_POW:
        {
            Mat2 base;
            int64_t ex = 0;
            if (!eval_mat_expr(e->args[0], vars, asg, nv, p, &base)) return false;
            if (!sym_int_exponent(e->args[1], &ex)) return false;
            if (ex < 0)
            {
                Mat2 inv;
                if (!mat2_inv(base, p, &inv)) return false;
                base = inv;
                ex = -ex;
            }
            Mat2 acc = mat2_identity();
            for (int64_t k = 0; k < ex; k++) acc = mat2_mul(acc, base, p);
            *out = acc;
            return true;
        }
        case SYM_FUNC:
        {
            if (e->nargs == 2 && (strcmp(e->name, "+") == 0 || strcmp(e->name, "*") == 0))
            {
                Mat2 a, b;
                if (!eval_mat_expr(e->args[0], vars, asg, nv, p, &a)) return false;
                if (!eval_mat_expr(e->args[1], vars, asg, nv, p, &b)) return false;
                *out = strcmp(e->name, "+") == 0 ? mat2_add(a, b, p) : mat2_mul(a, b, p);
                return true;
            }
            if (e->nargs == 2 && strcmp(e->name, "^") == 0)
            {
                Mat2 base;
                int64_t ex = 0;
                if (!eval_mat_expr(e->args[0], vars, asg, nv, p, &base)) return false;
                if (!sym_int_exponent(e->args[1], &ex)) return false;
                if (ex < 0)
                {
                    Mat2 inv;
                    if (!mat2_inv(base, p, &inv)) return false;
                    base = inv;
                    ex = -ex;
                }
                Mat2 acc = mat2_identity();
                for (int64_t k = 0; k < ex; k++) acc = mat2_mul(acc, base, p);
                *out = acc;
                return true;
            }
            return false;
        }
        default:
            return false;
    }
}

// ============================================================================
// Boolean lattice evaluator ("graphs": + is OR, * is AND)
// ============================================================================

static bool eval_bool_expr(const Sym *e, const char *const *vars, const int *asg,
                           size_t nv, int *out)
{
    if (!e) return false;
    switch (e->kind)
    {
        case SYM_NUM:
        {
            bool ok = false;
            int64_t v = sym_to_i64(e, &ok);
            if (!ok || (v != 0 && v != 1)) return false;
            *out = (int) v;
            return true;
        }
        case SYM_VAR:
        {
            int idx = var_index(vars, nv, e->name);
            if (idx < 0) return false;
            *out = asg[idx] ? 1 : 0;
            return true;
        }
        case SYM_ADD:
        case SYM_MUL:
        {
            int acc = e->kind == SYM_ADD ? 0 : 1;
            for (size_t i = 0; i < e->nargs; i++)
            {
                int v = 0;
                if (!eval_bool_expr(e->args[i], vars, asg, nv, &v)) return false;
                acc = e->kind == SYM_ADD ? (acc || v) : (acc && v);
            }
            *out = acc;
            return true;
        }
        case SYM_POW:
        {
            int base = 0;
            int64_t ex = 0;
            if (!eval_bool_expr(e->args[0], vars, asg, nv, &base)) return false;
            if (!sym_int_exponent(e->args[1], &ex)) return false;
            if (ex == 0) { *out = 1; return true; }
            if (ex < 0) return false;
            *out = base;
            return true;
        }
        case SYM_FUNC:
        {
            if (e->nargs == 1 && strcmp(e->name, "not") == 0)
            {
                int v = 0;
                if (!eval_bool_expr(e->args[0], vars, asg, nv, &v)) return false;
                *out = !v;
                return true;
            }
            if (e->nargs == 2 && (strcmp(e->name, "and") == 0 || strcmp(e->name, "or") == 0 ||
                                 strcmp(e->name, "+") == 0 || strcmp(e->name, "*") == 0))
            {
                int a = 0, b = 0;
                if (!eval_bool_expr(e->args[0], vars, asg, nv, &a)) return false;
                if (!eval_bool_expr(e->args[1], vars, asg, nv, &b)) return false;
                bool is_and = strcmp(e->name, "and") == 0 || strcmp(e->name, "*") == 0;
                *out = is_and ? (a && b) : (a || b);
                return true;
            }
            if (e->nargs == 2 && strcmp(e->name, "^") == 0)
            {
                int base = 0;
                int64_t ex = 0;
                if (!eval_bool_expr(e->args[0], vars, asg, nv, &base)) return false;
                if (!sym_int_exponent(e->args[1], &ex)) return false;
                if (ex == 0) { *out = 1; return true; }
                if (ex < 0) return false;
                *out = base;
                return true;
            }
            return false;
        }
        default:
            return false;
    }
}

// ============================================================================
// Integer sample evaluator
// ============================================================================

static char *statement_of(const Sym *lhs, const Sym *rhs, const char *kind, int size)
{
    Str s;
    str_init(&s);
    char *a = sym_to_str(lhs);
    char *b = sym_to_str(rhs);
    str_addf(&s, "%s == %s", a, b);
    free(a);
    free(b);
    char ctx[64];
    snprintf(ctx, sizeof(ctx), " over %s(%d)", kind, size);
    str_add(&s, ctx);
    return str_take(&s);
}

static char *statement_of_q(const Sym *lhs, const Sym *rhs)
{
    Str s;
    str_init(&s);
    char *a = sym_to_str(lhs);
    char *b = sym_to_str(rhs);
    str_addf(&s, "%s == %s", a, b);
    free(a);
    free(b);
    return str_take(&s);
}

// ============================================================================
// discover_test_identity
// ============================================================================

Discovery *discover_test_identity(const Sym *lhs, const Sym *rhs, const char *const *vars,
                                  size_t nvars, const char *kind, int size)
{
    const char *k = kind ? kind : "?";
    if (!lhs || !rhs) return disc_new("invalid", false, NULL, k);

    char *stmt = statement_of(lhs, rhs, k, size);
    Discovery *d = disc_new(stmt, true, NULL, k);
    free(stmt);
    if (sym_struct_eq(lhs, rhs))
    {
        free(d->explanation);
        d->explanation = strdup("identical after canonicalisation (use discover_nmul for non-commutative laws)");
        return d;
    }

    bool is_group = strcmp(k, "S_n") == 0;
    bool is_matrix = strcmp(k, "matrices") == 0;
    bool is_bool = strcmp(k, "graphs") == 0;
    bool is_mod = strcmp(k, "Z_n") == 0 || strcmp(k, "F_p") == 0;

    if (!is_group && !is_matrix && !is_bool && !is_mod)
    {
        free(d->explanation);
        d->explanation = strdup("unknown structure");
        d->holds = false;
        return d;
    }

    long p = (long) (size <= 1 ? 2 : size);

    // Domain size and the element table for the structure.
    long dom = 1;
    PermElem **elems = NULL;
    long nelems = 0;
    Mat2 *mats = NULL;

    if (is_mod) dom = p;
    else if (is_bool) dom = 2;
    else if (is_group)
    {
        long fact = 1;
        for (long i = 2; i <= p; i++) fact *= i;
        dom = fact;
        nelems = fact;
        elems = (PermElem **) malloc((size_t) nelems * sizeof(PermElem *));
        size_t nn = (size_t) p;
        size_t *perm = (size_t *) malloc(nn * sizeof(size_t));
        for (size_t i = 0; i < nn; i++) perm[i] = i;
        size_t *c = (size_t *) calloc(nn ? nn : 1, sizeof(size_t));
        long count = 0;
        for (;;)
        {
            if (count < nelems) elems[count++] = perm_from_array(nn, perm);
            size_t i = 0;
            while (i < nn)
            {
                if (c[i] < i)
                {
                    if (i % 2 == 0) { size_t t = perm[0]; perm[0] = perm[i]; perm[i] = t; }
                    else { size_t t = perm[c[i]]; perm[c[i]] = perm[i]; perm[i] = t; }
                    c[i]++;
                    break;
                }
                c[i] = 0;
                i++;
            }
            if (i >= nn) break;
        }
        free(perm);
        free(c);
    }
    else if (is_matrix)
    {
        long entries = p * p * p * p;
        dom = entries;
        mats = (Mat2 *) malloc((size_t) entries * sizeof(Mat2));
        for (long code = 0; code < entries; code++)
        {
            long c2 = code;
            Mat2 m;
            for (int e = 0; e < 4; e++)
            {
                m.m[e / 2][e % 2] = c2 % p;
                c2 /= p;
            }
            mats[code] = m;
        }
    }

    size_t nv = nvars > 6 ? 6 : nvars;
    long total = 1;
    bool too_large = false;
    for (size_t i = 0; i < nv; i++)
    {
        if (total > LONG_MAX / dom) { too_large = true; break; }
        total *= dom;
    }
    if (too_large) total = LONG_MAX;
    long step = total > 300000 ? total / 200000 + 1 : 1;

    for (long idx = 0; idx < total; idx += step)
    {
        long code = idx;
        long digit[6] = { 0, 0, 0, 0, 0, 0 };
        for (size_t i = 0; i < nv; i++)
        {
            digit[i] = code % dom;
            code /= dom;
        }

        bool ok = false, differ = false;
        char witness[1024];
        witness[0] = '\0';

        if (is_mod)
        {
            long a = 0, b = 0;
            ok = eval_mod_expr(lhs, vars, digit, nv, p, &a) &&
                 eval_mod_expr(rhs, vars, digit, nv, p, &b);
            if (ok && a != b)
            {
                differ = true;
                Str w; str_init(&w);
                for (size_t i = 0; i < nv; i++)
                    str_addf(&w, "%s=%ld%s", vars[i], digit[i], i + 1 < nv ? ", " : "");
                if (nv > 0) str_add(&w, "; ");
                str_addf(&w, "lhs=%ld, rhs=%ld", a, b);
                snprintf(witness, sizeof(witness), "%s", w.p ? w.p : "");
                free(w.p);
            }
        }
        else if (is_group)
        {
            PermElem *assigned[6] = { NULL, NULL, NULL, NULL, NULL, NULL };
            for (size_t i = 0; i < nv; i++) assigned[i] = elems[digit[i]];
            PermElem *la = NULL, *ra = NULL;
            if (eval_perm_expr(lhs, vars, assigned, nv, (size_t) p, &la) &&
                eval_perm_expr(rhs, vars, assigned, nv, (size_t) p, &ra))
            {
                ok = true;
                differ = !perm_eq(la, ra);
                if (differ)
                {
                    Str w; str_init(&w);
                    for (size_t i = 0; i < nv; i++)
                    {
                        char *ps = perm_to_str(assigned[i]);
                        str_addf(&w, "%s=%s%s", vars[i], ps, i + 1 < nv ? ", " : "");
                        free(ps);
                    }
                    char *ls = perm_to_str(la);
                    char *rs = perm_to_str(ra);
                    if (nv > 0) str_add(&w, "; ");
                    str_addf(&w, "lhs=%s, rhs=%s", ls, rs);
                    snprintf(witness, sizeof(witness), "%s", w.p ? w.p : "");
                    free(w.p); free(ls); free(rs);
                }
                perm_free(la);
                perm_free(ra);
            }
        }
        else if (is_matrix)
        {
            Mat2 assigned[6];
            for (size_t i = 0; i < 6; i++) assigned[i] = mat2_zero();
            for (size_t i = 0; i < nv; i++) assigned[i] = mats[digit[i]];
            Mat2 a, b;
            if (eval_mat_expr(lhs, vars, assigned, nv, p, &a) &&
                eval_mat_expr(rhs, vars, assigned, nv, p, &b))
            {
                ok = true;
                for (int i = 0; i < 2 && !differ; i++)
                    for (int j = 0; j < 2 && !differ; j++)
                        if (a.m[i][j] != b.m[i][j]) differ = true;
                if (differ)
                {
                    Str w; str_init(&w);
                    for (size_t v = 0; v < nv; v++)
                        str_addf(&w, "%s=[[%ld,%ld],[%ld,%ld]]%s", vars[v],
                                 assigned[v].m[0][0], assigned[v].m[0][1],
                                 assigned[v].m[1][0], assigned[v].m[1][1],
                                 v + 1 < nv ? ", " : "");
                    if (nv > 0) str_add(&w, "; ");
                    str_addf(&w, "lhs=[[%ld,%ld],[%ld,%ld]], rhs=[[%ld,%ld],[%ld,%ld]]",
                             a.m[0][0], a.m[0][1], a.m[1][0], a.m[1][1],
                             b.m[0][0], b.m[0][1], b.m[1][0], b.m[1][1]);
                    snprintf(witness, sizeof(witness), "%s", w.p ? w.p : "");
                    free(w.p);
                }
            }
        }
        else if (is_bool)
        {
            int assigned[6] = { 0, 0, 0, 0, 0, 0 };
            for (size_t i = 0; i < nv; i++) assigned[i] = (int) digit[i];
            int a = 0, b = 0;
            if (eval_bool_expr(lhs, vars, assigned, nv, &a) &&
                eval_bool_expr(rhs, vars, assigned, nv, &b))
            {
                ok = true;
                differ = a != b;
                if (differ)
                {
                    Str w; str_init(&w);
                    for (size_t i = 0; i < nv; i++)
                        str_addf(&w, "%s=%d%s", vars[i], assigned[i], i + 1 < nv ? ", " : "");
                    if (nv > 0) str_add(&w, "; ");
                    str_addf(&w, "lhs=%d, rhs=%d", a, b);
                    snprintf(witness, sizeof(witness), "%s", w.p ? w.p : "");
                    free(w.p);
                }
            }
        }

        if (ok && differ)
        {
            free(d->witness);
            d->witness = strdup(witness);
            d->holds = false;
            free(d->explanation);
            d->explanation = strdup(k);
            if (elems)
            {
                for (long i = 0; i < nelems; i++) perm_free(elems[i]);
                free(elems);
            }
            free(mats);
            return d;
        }
    }

    if (elems)
    {
        for (long i = 0; i < nelems; i++) perm_free(elems[i]);
        free(elems);
    }
    free(mats);
    return d;
}

// ============================================================================
// discover_counterexample
// ============================================================================

Discovery *discover_counterexample(const Sym *lhs, const Sym *rhs, const char *const *vars,
                                   size_t nvars, long bound)
{
    if (bound < 0) bound = 0;
    if (nvars > 4) nvars = 4;

    long total = 1;
    for (size_t i = 0; i < nvars; i++) total *= (2 * bound + 1);
    long step = total > 200000 ? total / 200000 + 1 : 1;

    BigRat **asg = (BigRat **) calloc((nvars ? nvars : 1), sizeof(BigRat *));
    for (long idx = 0; idx < total; idx += step)
    {
        long code = idx;
        for (size_t i = 0; i < nvars; i++)
        {
            long v = code % (2 * bound + 1);
            code /= (2 * bound + 1);
            v -= bound;
            if (asg[i]) bq_free(asg[i]);
            asg[i] = bq_from_i64(v, 1);
        }

        BigRat *a = NULL, *b = NULL;
        bool ok = eval_q_expr(lhs, vars, asg, nvars, &a) &&
                  eval_q_expr(rhs, vars, asg, nvars, &b);
        if (!ok)
        {
            if (a) bq_free(a);
            if (b) bq_free(b);
            continue;
        }

        if (bq_cmp(a, b) != 0)
        {
            Str w;
            str_init(&w);
            for (size_t i = 0; i < nvars; i++)
            {
                char *vs = bq_to_str(asg[i]);
                str_addf(&w, "%s=%s%s", vars[i], vs, i + 1 < nvars ? ", " : "");
                free(vs);
            }
            char *as = bq_to_str(a);
            char *bs = bq_to_str(b);
            if (nvars > 0) str_add(&w, "; ");
            str_addf(&w, "lhs=%s, rhs=%s", as, bs);
            free(as);
            free(bs);

            char *qstmt = statement_of_q(lhs, rhs);
            Discovery *d = disc_new(qstmt, false, str_take(&w), "integer samples");
            free(qstmt);
            bq_free(a);
            bq_free(b);
            for (size_t i = 0; i < nvars; i++) bq_free(asg[i]);
            free(asg);
            return d;
        }
        bq_free(a);
        bq_free(b);
    }

    for (size_t i = 0; i < nvars; i++) bq_free(asg[i]);
    free(asg);

    char expl[128];
    snprintf(expl, sizeof(expl), "integer samples in [-%ld,%ld]", bound, bound);
    return disc_new(statement_of_q(lhs, rhs), true, NULL, expl);
}

// ============================================================================
// Group law enumeration
// ============================================================================

static Sym *holds_entry(const char *label, bool value)
{
    return sym_func2("holds", sym_var(label), sym_int(value ? 1 : 0));
}

Sym *discover_group_laws(int max_order)
{
    if (max_order < 2) max_order = 2;
    if (max_order > 6) max_order = 6;

    Sym **entries = (Sym **) malloc(256 * sizeof(Sym *));
    size_t n = 0;
    char label[128];

    // Cyclic groups Z_n
    for (int order = 2; order <= max_order; order++)
    {
        bool assoc = true, identity = true, inverses = true, commutative = true;
        for (int a = 0; a < order; a++)
            for (int b = 0; b < order; b++)
            {
                if (mod_norm(a + b, order) != mod_norm(b + a, order)) commutative = false;
                for (int c = 0; c < order; c++)
                {
                    int l = mod_norm(mod_norm(a + b, order) + c, order);
                    int r = mod_norm(a + mod_norm(b + c, order), order);
                    if (l != r) assoc = false;
                }
            }
        for (int a = 0; a < order; a++)
        {
            bool has_inv = false;
            for (int b = 0; b < order; b++)
                if (mod_norm(a + b, order) == 0) has_inv = true;
            if (!has_inv) inverses = false;
        }
        snprintf(label, sizeof(label), "Z_%d.associativity", order);
        entries[n++] = holds_entry(label, assoc);
        snprintf(label, sizeof(label), "Z_%d.identity", order);
        entries[n++] = holds_entry(label, identity);
        snprintf(label, sizeof(label), "Z_%d.inverses", order);
        entries[n++] = holds_entry(label, inverses);
        snprintf(label, sizeof(label), "Z_%d.commutativity", order);
        entries[n++] = holds_entry(label, commutative);
    }

    // Symmetric groups S_n
    for (int order = 2; order <= (max_order < 5 ? max_order : 5); order++)
    {
        size_t nn = (size_t) order;
        size_t factorial = 1;
        for (size_t i = 2; i <= nn; i++) factorial *= i;

        // Enumerate permutations via Heap's algorithm into an array.
        PermElem **elems = (PermElem **) malloc(factorial * sizeof(PermElem *));
        size_t count = 0;
        size_t *perm = (size_t *) malloc(nn * sizeof(size_t));
        for (size_t i = 0; i < nn; i++) perm[i] = i;
        size_t *c = (size_t *) calloc(nn ? nn : 1, sizeof(size_t));
        for (;;)
        {
            elems[count++] = perm_from_array(nn, perm);
            size_t i = 0;
            while (i < nn)
            {
                if (c[i] < i)
                {
                    if (i % 2 == 0)
                    {
                        size_t t = perm[0]; perm[0] = perm[i]; perm[i] = t;
                    }
                    else
                    {
                        size_t t = perm[c[i]]; perm[c[i]] = perm[i]; perm[i] = t;
                    }
                    c[i]++;
                    break;
                }
                c[i] = 0;
                i++;
            }
            if (i >= nn) break;
        }
        free(perm);
        free(c);

        bool assoc = true, identity = true, inverses = true, commutative = true;
        PermElem *id = perm_identity(nn);
        for (size_t a = 0; a < count; a++)
        {
            PermElem *ai = perm_compose(elems[a], id);
            if (!perm_eq(ai, elems[a])) identity = false;
            perm_free(ai);

            PermElem *inv = perm_inverse(elems[a]);
            PermElem *chk = perm_compose(elems[a], inv);
            if (!perm_eq(chk, id)) inverses = false;
            perm_free(inv);
            perm_free(chk);

            for (size_t b = 0; b < count; b++)
            {
                PermElem *ab = perm_compose(elems[a], elems[b]);
                PermElem *ba = perm_compose(elems[b], elems[a]);
                if (!perm_eq(ab, ba)) commutative = false;
                perm_free(ba);

                for (size_t cc = 0; cc < count; cc++)
                {
                    PermElem *bc = perm_compose(elems[b], elems[cc]);
                    PermElem *l = perm_compose(ab, elems[cc]);
                    PermElem *r = perm_compose(elems[a], bc);
                    if (!perm_eq(l, r)) assoc = false;
                    perm_free(bc);
                    perm_free(l);
                    perm_free(r);
                }
                perm_free(ab);
            }
        }
        perm_free(id);
        for (size_t i = 0; i < count; i++) perm_free(elems[i]);
        free(elems);

        snprintf(label, sizeof(label), "S_%d.associativity", order);
        entries[n++] = holds_entry(label, assoc);
        snprintf(label, sizeof(label), "S_%d.identity", order);
        entries[n++] = holds_entry(label, identity);
        snprintf(label, sizeof(label), "S_%d.inverses", order);
        entries[n++] = holds_entry(label, inverses);
        snprintf(label, sizeof(label), "S_%d.commutativity", order);
        entries[n++] = holds_entry(label, commutative);
    }

    Sym *r = sym_list(entries, n);
    return r;
}

// ============================================================================
// Linear-relation mining (RREF over Q)
// ============================================================================

static void qmat_free(BigRat **A, size_t m, size_t n)
{
    if (!A) return;
    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; j < n; j++) bq_free(A[i * n + j]);
    free(A);
}

// Moves a rational vector to the smallest integer vector.
static bool integerise(BigRat **v, size_t n, int64_t **out)
{
    BigInt *lcm = bi_from_i64(1);
    for (size_t i = 0; i < n; i++)
    {
        BigInt *d = bi_copy(v[i]->den);
        BigInt *g = bi_gcd(lcm, d);
        BigInt *t = bi_div(d, g);
        BigInt *l = bi_mul(lcm, t);
        bi_free(t);
        bi_free(g);
        bi_free(d);
        bi_free(lcm);
        lcm = l;
    }

    BigInt *gcd = bi_new();
    int64_t *ints = (int64_t *) calloc(n, sizeof(int64_t));
    for (size_t i = 0; i < n; i++)
    {
        BigInt *scale = bi_div(lcm, v[i]->den);
        BigInt *num = bi_mul(v[i]->num, scale);
        bi_free(scale);
        bool ok = false;
        ints[i] = bi_to_i64(num, &ok);
        if (!ok) { ints[i] = 0; }
        BigInt *g2 = bi_gcd(gcd, num);
        bi_free(gcd);
        gcd = g2;
        bi_free(num);
    }
    bi_free(lcm);

    bool ok = !bi_is_zero(gcd) && !bi_is_one(gcd);
    if (ok)
    {
        for (size_t i = 0; i < n; i++)
        {
            BigInt *b = bi_from_i64(ints[i]);
            BigInt *q = bi_div(b, gcd);
            bool iok = false;
            ints[i] = bi_to_i64(q, &iok);
            if (!iok) ok = false;
            bi_free(q);
            bi_free(b);
        }
    }
    bi_free(gcd);

    *out = ints;
    return true;
}

Sym *discover_relations(const Sym **exprs, size_t n, const char *const *vars, size_t nvars, long bound)
{
    if (!exprs || n < 2) return sym_list(NULL, 0);
    if (bound < 1) bound = 1;
    if (bound > 8) bound = 8;
    if (nvars > 3) nvars = 3;
    if (n > 32) n = 32;

    // Enumerate sample points.
    size_t max_points = 64;
    long **points = (long **) malloc(max_points * sizeof(long *));
    size_t npoints = 0;
    long total = 1;
    for (size_t i = 0; i < nvars; i++) total *= (2 * bound + 1);
    long step = total > (long) max_points ? total / (long) max_points + 1 : 1;

    for (long idx = 0; idx < total && npoints < max_points; idx += step)
    {
        long *pt = (long *) malloc((nvars ? nvars : 1) * sizeof(long));
        long code = idx;
        for (size_t i = 0; i < nvars; i++)
        {
            pt[i] = code % (2 * bound + 1) - bound;
            code /= (2 * bound + 1);
        }
        points[npoints++] = pt;
    }

    // Evaluate expressions at each point.
    BigRat **A = (BigRat **) calloc(npoints * n, sizeof(BigRat *));
    size_t rows = 0;
    BigRat **asg = (BigRat **) malloc((nvars ? nvars : 1) * sizeof(BigRat *));

    for (size_t pi = 0; pi < npoints; pi++)
    {
        for (size_t vi = 0; vi < nvars; vi++) asg[vi] = bq_from_i64(points[pi][vi], 1);
        bool ok = true;
        BigRat *row[32];
        for (size_t ei = 0; ei < n && ei < 32; ei++)
        {
            row[ei] = NULL;
            if (!eval_q_expr(exprs[ei], vars, asg, nvars, &row[ei])) ok = false;
        }
        for (size_t vi = 0; vi < nvars; vi++) bq_free(asg[vi]);

        if (ok)
        {
            for (size_t ei = 0; ei < n; ei++)
                A[rows * n + ei] = row[ei];
            rows++;
        }
        else
        {
            for (size_t ei = 0; ei < n; ei++) if (row[ei]) bq_free(row[ei]);
        }
    }
    free(asg);
    for (size_t i = 0; i < npoints; i++) free(points[i]);
    free(points);

    if (rows == 0) { free(A); return sym_list(NULL, 0); }

    // RREF over Q.
    size_t *pivots = (size_t *) malloc((rows < n ? rows : n) * sizeof(size_t));
    size_t rank = 0;
    for (size_t col = 0, row = 0; col < n && row < rows; col++)
    {
        size_t sel = rows;
        for (size_t r = row; r < rows; r++)
            if (!bq_is_zero(A[r * n + col])) { sel = r; break; }
        if (sel == rows) continue;

        if (sel != row)
            for (size_t j = 0; j < n; j++)
            {
                BigRat *t = A[row * n + j];
                A[row * n + j] = A[sel * n + j];
                A[sel * n + j] = t;
            }

        BigRat *pivot = bq_copy(A[row * n + col]);
        for (size_t j = 0; j < n; j++)
        {
            bool ok = false;
            BigRat *q = bq_div(A[row * n + j], pivot, &ok);
            bq_free(A[row * n + j]);
            A[row * n + j] = (q && ok) ? q : bq_from_i64(0, 1);
        }
        bq_free(pivot);

        for (size_t r = 0; r < rows; r++)
        {
            if (r == row) continue;
            BigRat *factor = bq_copy(A[r * n + col]);
            if (bq_is_zero(factor)) { bq_free(factor); continue; }
            for (size_t j = 0; j < n; j++)
            {
                BigRat *prod = bq_mul(factor, A[row * n + j]);
                BigRat *nv = bq_sub(A[r * n + j], prod);
                bq_free(prod);
                bq_free(A[r * n + j]);
                A[r * n + j] = nv;
            }
            bq_free(factor);
        }

        pivots[rank++] = col;
        row++;
    }

    // Nullspace basis: one vector per free column.
    Sym **relations = (Sym **) malloc(n * sizeof(Sym *));
    size_t nrel = 0;

    bool *is_pivot = (bool *) calloc(n, sizeof(bool));
    for (size_t i = 0; i < rank; i++) is_pivot[pivots[i]] = true;

    for (size_t free_col = 0; free_col < n; free_col++)
    {
        if (is_pivot[free_col]) continue;

        BigRat **v = (BigRat **) calloc(n, sizeof(BigRat *));
        for (size_t i = 0; i < n; i++) v[i] = bq_from_i64(0, 1);
        bq_free(v[free_col]);
        v[free_col] = bq_from_i64(1, 1);
        for (size_t r = 0; r < rank; r++)
        {
            bq_free(v[pivots[r]]);
            v[pivots[r]] = bq_neg(A[r * n + free_col]);
        }

        int64_t *ints = NULL;
        integerise(v, n, &ints);
        for (size_t i = 0; i < n; i++) bq_free(v[i]);
        free(v);

        bool all_zero = true;
        int64_t maxc = 0;
        for (size_t i = 0; i < n; i++)
        {
            if (ints[i] != 0) all_zero = false;
            int64_t a = ints[i] < 0 ? -ints[i] : ints[i];
            if (a > maxc) maxc = a;
        }

        if (!all_zero && maxc <= 64)
        {
            // Build the relation with ordered constructors so it stays visible.
            Sym *acc = NULL;
            for (size_t i = 0; i < n; i++)
            {
                if (ints[i] == 0) continue;
                Sym *term = discover_nmul(sym_int(ints[i]), sym_ref((Sym *) exprs[i]));
                acc = acc ? discover_nadd(acc, term) : term;
            }
            if (acc) relations[nrel++] = sym_rel("=", acc, sym_int(0));
        }
        free(ints);
    }

    free(is_pivot);
    free(pivots);
    qmat_free(A, rows, n);
    Sym *r = sym_list(relations, nrel);
    return r;
}
