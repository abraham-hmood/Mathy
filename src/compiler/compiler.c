#include <compiler/compiler.h>
#include <io/file.h>
#include <lexicon/lexicon.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_equations = 0;

static void compileExpr(ASTNode *node, ByteBuffer *bb);

static void compileExpr(ASTNode *node, ByteBuffer *bb)
{
    if (!node || !bb) return;

    switch (node->type)
    {
        case AST_NUMBER:
        {
            // Numeric literals are carried as text and parsed exactly by the VM,
            // so 0.1 is the rational 1/10 rather than a binary float.
            emitByte(bb, OP_PUSH_EXACT);
            emitString(bb, (char *) node->value);
            break;
        }

        case AST_VARIABLE:
        {
            emitByte(bb, OP_LOAD_VAR);
            emitString(bb, (char *) node->value);
            break;
        }

        case AST_UNARY_OPERATION:
        {
            compileExpr(node->left, bb);
            if (strcmp((char *) node->value, "-") == 0) emitByte(bb, OP_NEG);
            break;
        }

        case AST_BINARY_OPERATION:
        {
            compileExpr(node->left, bb);
            compileExpr(node->right, bb);

            const char *op = (char *) node->value;
            if (strcmp(op, "+") == 0) emitByte(bb, OP_ADD);
            else if (strcmp(op, "-") == 0) emitByte(bb, OP_SUB);
            else if (strcmp(op, "*") == 0) emitByte(bb, OP_MUL);
            else if (strcmp(op, "/") == 0) emitByte(bb, OP_DIV);
            else if (strcmp(op, "%") == 0) emitByte(bb, OP_MOD);
            else if (strcmp(op, "^") == 0) emitByte(bb, OP_POW);
            else if (strcmp(op, "<") == 0 || strcmp(op, "<=") == 0 ||
                     strcmp(op, ">") == 0 || strcmp(op, ">=") == 0 ||
                     strcmp(op, "!=") == 0)
            {
                // Relation values: the name is carried in the bytecode.
                emitByte(bb, OP_MAKE_REL_OP);
                emitString(bb, op);
            }
            break;
        }

        case AST_LIST:
        {
            for (size_t i = 0; i < node->nargs; i++) compileExpr(node->args[i], bb);
            emitByte(bb, OP_MAKE_LIST);
            emitByte(bb, (uint8_t) (node->nargs & 0xFFFF));
            emitByte(bb, (uint8_t) ((node->nargs >> 8) & 0xFF));
            break;
        }

        case AST_FUNCTION_CALL:
        {
            for (size_t i = 0; i < node->nargs; i++) compileExpr(node->args[i], bb);
            emitByte(bb, OP_CALL);
            emitString(bb, (char *) node->value);
            emitByte(bb, (uint8_t) (node->nargs > 255 ? 255 : node->nargs));
            break;
        }

        case AST_ASSIGNMENT:
        {
            // Inside an expression, '=' builds a relation value.
            compileExpr(node->left, bb);
            compileExpr(node->right, bb);
            emitByte(bb, OP_MAKE_REL);
            break;
        }

        default:
            break;
    }
}

static void compileStatement(ASTNode *node, ByteBuffer *bb)
{
    if (node && node->type == AST_ASSIGNMENT)
    {
        if (node->left && node->left->type == AST_VARIABLE)
        {
            compileExpr(node->right, bb);
            emitByte(bb, OP_STORE_VAR);
            emitString(bb, (char *) node->left->value);
            return;
        }
        // A top-level equation feeds the solver.
        compileExpr(node->left, bb);
        compileExpr(node->right, bb);
        emitByte(bb, OP_EQUATE);
        g_equations++;
        return;
    }

    compileExpr(node, bb);
    emitByte(bb, OP_PRINT);
}

ByteBuffer *compileAST(ASTNode *program)
{
    ByteBuffer *bb = newByteBuffer();
    if (!bb) return NULL;

    g_equations = 0;

    ASTNode *curr = program;
    while (curr)
    {
        compileStatement(curr, bb);
        curr = curr->next;
    }

    if (g_equations > 0) emitByte(bb, OP_SOLVE_ALL);
    emitByte(bb, OP_PRINT_ENV);
    emitByte(bb, OP_HALT);

    return bb;
}

bool compileFileToBinary(const char *sourceFile, const char *binaryFile)
{
    File file = openFile((String) sourceFile, "r");
    if (!file)
    {
        fprintf(stderr, "Error: Failed to open source file '%s'\n", sourceFile);
        return false;
    }

    Object content = file->readFromFile(file);
    if (!content)
    {
        fprintf(stderr, "Error: Could not read content from '%s'\n", sourceFile);
        return false;
    }

    Lexer *lexer = newLexer((String) content);
    if (!lexer)
    {
        fprintf(stderr, "Error: Failed to initialize lexer for '%s'\n", sourceFile);
        return false;
    }

    ASTNode *ast = parseProgram(lexer);
    if (!ast)
    {
        fprintf(stderr, "Error: Parsing '%s' produced no AST\n", sourceFile);
        return false;
    }

    ByteBuffer *bb = compileAST(ast);
    if (!bb)
    {
        fprintf(stderr, "Error: Compilation failed for '%s'\n", sourceFile);
        return false;
    }

    bool success = saveBytecode(bb, binaryFile);
    freeByteBuffer(bb);
    return success;
}
