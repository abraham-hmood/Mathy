#include <tree/tree.h>

//Constructors for the node
ASTNode *makeInitialTree()
{
    ASTNode *tree = (ASTNode *) calloc(1, sizeof(ASTNode));
    if(!tree)
    {
        printf("Failed to create AST node");
        return NULL;
    }
    tree->makeNumberNode = makeNumberNode;
    tree->makeVariableNode = makeVariableNode;
    tree->makeUnaryNode = makeUnaryNode;
    tree->makeBinaryNode = makeBinaryNode;
    tree->next = NULL;

    return tree;
}

ASTNode *makeNumberNode(Object value)
{
    ASTNode *node = makeInitialTree();
    if(!node) return NULL;
    node->type = AST_NUMBER;
    node->value = strdup((String) value);
    return node;
}

ASTNode *makeVariableNode(Object name)
{
    ASTNode *node = makeInitialTree();
    if(!node) return NULL;
    node->type = AST_VARIABLE;
    node->value = strdup((String) name);
    return node;
}

ASTNode *makeUnaryNode(Object operation, ASTNode *operand)
{
    ASTNode *node = makeInitialTree();
    if(!node) return NULL;
    node->type = AST_UNARY_OPERATION;
    node->value = strdup((String) operation);
    node->left = operand;
    return node;
}

ASTNode *makeBinaryNode(Object operation, ASTNode *left, ASTNode *right)
{
    ASTNode *node = makeInitialTree();
    if(!node) return NULL;
    node->type = (strcmp((String) operation, "=") == 0) ? AST_ASSIGNMENT : AST_BINARY_OPERATION;
    node->value = strdup((String) operation);
    node->left = left;
    node->right = right;
    return node;
}

ASTNode *makeFunctionCallNode(Object name, ASTNode *arg1, ASTNode *arg2)
{
    ASTNode *node = makeInitialTree();
    if(!node) return NULL;
    node->type = AST_FUNCTION_CALL;
    node->value = strdup((String) name);
    node->left = arg1;
    node->right = arg2;
    return node;
}

// -------------------------------------------------------------
// Parser Implementation
// -------------------------------------------------------------

typedef struct
{
    Token *currentToken;
} Parser;

static Boolean matchOperator(Parser *p, const char *op)
{
    if (p->currentToken == NULL)
    {
        return false;
    }

    if (p->currentToken->type == OPERATOR && strcmp((char *) p->currentToken->tokenValue, op) == 0)
    {
        p->currentToken = p->currentToken->nextToken;
        return true;
    }
    if (strcmp(op, "/") == 0 && p->currentToken->type == SLASH)
    {
        p->currentToken = p->currentToken->nextToken;
        return true;
    }
    if (strcmp(op, "%") == 0 && p->currentToken->type == REMAINDER)
    {
        p->currentToken = p->currentToken->nextToken;
        return true;
    }
    return false;
}

static ASTNode *parseExpression(Parser *p);

static ASTNode *parsePrimary(Parser *p)
{
    if (p->currentToken == NULL || p->currentToken->type == TOKEN_EOF)
    {
        return NULL;
    }

    if (p->currentToken->type == INTEGER || p->currentToken->type == DECIMAL)
    {
        Token *tok = p->currentToken;
        p->currentToken = p->currentToken->nextToken;
        return makeNumberNode(tok->tokenValue);
    }

    if (p->currentToken->type == VARIABLE)
    {
        Token *tok = p->currentToken;
        p->currentToken = p->currentToken->nextToken;
        if (p->currentToken != NULL && p->currentToken->type == LPAREN)
        {
            p->currentToken = p->currentToken->nextToken; // consume '('
            ASTNode *arg1 = parseExpression(p);
            ASTNode *arg2 = NULL;
            if (p->currentToken != NULL && p->currentToken->type == COMMA)
            {
                p->currentToken = p->currentToken->nextToken; // consume ','
                arg2 = parseExpression(p);
            }
            if (p->currentToken != NULL && p->currentToken->type == RPAREN)
            {
                p->currentToken = p->currentToken->nextToken; // consume ')'
            }
            return makeFunctionCallNode(tok->tokenValue, arg1, arg2);
        }
        return makeVariableNode(tok->tokenValue);
    }

    if (p->currentToken->type == LPAREN)
    {
        p->currentToken = p->currentToken->nextToken; // consume '('
        ASTNode *expr = parseExpression(p);
        if (p->currentToken != NULL && p->currentToken->type == RPAREN)
        {
            p->currentToken = p->currentToken->nextToken; // consume ')'
        }
        else
        {
            fprintf(stderr, "Syntax Error: Expected ')'\n");
        }
        return expr;
    }

    // Skip unknown token to avoid infinite loop
    p->currentToken = p->currentToken->nextToken;
    return NULL;
}

static ASTNode *parseUnary(Parser *p)
{
    if (matchOperator(p, "+"))
    {
        ASTNode *operand = parseUnary(p);
        return makeUnaryNode("+", operand);
    }
    if (matchOperator(p, "-"))
    {
        ASTNode *operand = parseUnary(p);
        return makeUnaryNode("-", operand);
    }
    return parsePrimary(p);
}

static ASTNode *parsePower(Parser *p)
{
    ASTNode *left = parseUnary(p);
    if (matchOperator(p, "^"))
    {
        ASTNode *right = parsePower(p);
        return makeBinaryNode("^", left, right);
    }
    return left;
}

static ASTNode *parseMultiplicative(Parser *p)
{
    ASTNode *left = parsePower(p);

    while (p->currentToken != NULL)
    {
        if (matchOperator(p, "*"))
        {
            ASTNode *right = parsePower(p);
            left = makeBinaryNode("*", left, right);
        }
        else if (matchOperator(p, "/"))
        {
            ASTNode *right = parsePower(p);
            left = makeBinaryNode("/", left, right);
        }
        else if (matchOperator(p, "%"))
        {
            ASTNode *right = parsePower(p);
            left = makeBinaryNode("%", left, right);
        }
        else
        {
            break;
        }
    }

    return left;
}

static ASTNode *parseAdditive(Parser *p)
{
    ASTNode *left = parseMultiplicative(p);

    while (p->currentToken != NULL)
    {
        if (matchOperator(p, "+"))
        {
            ASTNode *right = parseMultiplicative(p);
            left = makeBinaryNode("+", left, right);
        }
        else if (matchOperator(p, "-"))
        {
            ASTNode *right = parseMultiplicative(p);
            left = makeBinaryNode("-", left, right);
        }
        else
        {
            break;
        }
    }

    return left;
}

static ASTNode *parseExpression(Parser *p)
{
    ASTNode *left = parseAdditive(p);

    if (matchOperator(p, "="))
    {
        ASTNode *right = parseExpression(p);
        return makeBinaryNode("=", left, right);
    }

    return left;
}

static ASTNode *parseStatement(Parser *p)
{
    while (p->currentToken != NULL && p->currentToken->type == NLINE)
    {
        p->currentToken = p->currentToken->nextToken;
    }

    if (p->currentToken == NULL || p->currentToken->type == TOKEN_EOF)
    {
        return NULL;
    }

    ASTNode *stmt = parseExpression(p);

    while (p->currentToken != NULL && p->currentToken->type == NLINE)
    {
        p->currentToken = p->currentToken->nextToken;
    }

    return stmt;
}

ASTNode *parseTokens(Token *firstToken)
{
    Parser parser;
    parser.currentToken = firstToken;

    ASTNode *head = NULL;
    ASTNode *tail = NULL;

    while (parser.currentToken != NULL && parser.currentToken->type != TOKEN_EOF)
    {
        ASTNode *stmt = parseStatement(&parser);
        if (stmt == NULL)
        {
            break;
        }

        if (head == NULL)
        {
            head = stmt;
            tail = stmt;
        }
        else
        {
            tail->next = stmt;
            tail = stmt;
        }
    }

    return head;
}

ASTNode *parseProgram(Lexer *lexer)
{
    if (lexer == NULL)
    {
        return NULL;
    }
    Token *first = tokenizeAll(lexer);
    return parseTokens(first);
}

// -------------------------------------------------------------
// Pretty-Printer for AST
// -------------------------------------------------------------

void printAST(ASTNode *node, int indent)
{
    if (node == NULL)
    {
        return;
    }

    for (int i = 0; i < indent; i++)
    {
        printf("  ");
    }

    switch (node->type)
    {
        case AST_NUMBER:
            printf("Number: %s\n", (char *) node->value);
            break;
        case AST_VARIABLE:
            printf("Variable: %s\n", (char *) node->value);
            break;
        case AST_UNARY_OPERATION:
            printf("UnaryOp: %s\n", (char *) node->value);
            printAST(node->left, indent + 1);
            break;
        case AST_BINARY_OPERATION:
            printf("BinaryOp (%s)\n", (char *) node->value);
            printAST(node->left, indent + 1);
            printAST(node->right, indent + 1);
            break;
        case AST_ASSIGNMENT:
            printf("Assignment (=)\n");
            printAST(node->left, indent + 1);
            printAST(node->right, indent + 1);
            break;
        case AST_FUNCTION_CALL:
            printf("FunctionCall (%s)\n", (char *) node->value);
            printAST(node->left, indent + 1);
            if (node->right) printAST(node->right, indent + 1);
            break;
        default:
            printf("Unknown AST Node (%d)\n", node->type);
            break;
    }
}

void printProgramAST(ASTNode *program)
{
    int index = 1;
    ASTNode *curr = program;
    while (curr != NULL)
    {
        printf("=== AST Statement #%d ===\n", index++);
        printAST(curr, 0);
        printf("\n");
        curr = curr->next;
    }
}
