#include <compiler/compiler.h>
#include <io/file.h>
#include <lexicon/lexicon.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void compileNode(ASTNode *node, ByteBuffer *bb)
{
    if (!node || !bb) return;

    switch (node->type)
    {
        case AST_NUMBER:
        {
            double val = atof((char *) node->value);
            emitByte(bb, OP_PUSH_NUM);
            emitDouble(bb, val);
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
            compileNode(node->left, bb);
            if (strcmp((char *) node->value, "-") == 0)
            {
                emitByte(bb, OP_NEG);
            }
            break;
        }

        case AST_BINARY_OPERATION:
        {
            compileNode(node->left, bb);
            compileNode(node->right, bb);

            const char *op = (char *) node->value;
            if (strcmp(op, "+") == 0) emitByte(bb, OP_ADD);
            else if (strcmp(op, "-") == 0) emitByte(bb, OP_SUB);
            else if (strcmp(op, "*") == 0) emitByte(bb, OP_MUL);
            else if (strcmp(op, "/") == 0) emitByte(bb, OP_DIV);
            else if (strcmp(op, "%") == 0) emitByte(bb, OP_MOD);
            else if (strcmp(op, "^") == 0) emitByte(bb, OP_POW);
            break;
        }

        case AST_FUNCTION_CALL:
        {
            compileNode(node->left, bb); // Expression argument
            const char *fn = (char *) node->value;
            const char *var = (node->right && node->right->value) ? (char *) node->right->value : "x";

            if (strcmp(fn, "diff") == 0 || strcmp(fn, "d") == 0)
            {
                emitByte(bb, OP_DIFF);
                emitString(bb, var);
            }
            else if (strcmp(fn, "integrate") == 0 || strcmp(fn, "int") == 0)
            {
                emitByte(bb, OP_INTEG);
                emitString(bb, var);
            }
            break;
        }

        case AST_ASSIGNMENT:
        {
            if (node->left && node->left->type == AST_VARIABLE)
            {
                // Explicit variable assignment: y = expression
                compileNode(node->right, bb);
                emitByte(bb, OP_STORE_VAR);
                emitString(bb, (char *) node->left->value);
            }
            else
            {
                // General algebraic equation: expr1 = expr2
                compileNode(node->left, bb);
                compileNode(node->right, bb);
                emitByte(bb, OP_EQUATE);
            }
            break;
        }

        default:
            break;
    }
}

ByteBuffer *compileAST(ASTNode *program)
{
    ByteBuffer *bb = newByteBuffer();
    if (!bb) return NULL;

    ASTNode *curr = program;
    while (curr)
    {
        compileNode(curr, bb);
        curr = curr->next;
    }

    // Emit final instructions to solve and display
    emitByte(bb, OP_SOLVE_ALL);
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

