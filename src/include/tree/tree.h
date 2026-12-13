#ifndef __TREE__
#define __TREE__
#include <data/types.h>
#include <data/tokens.h>
#include <lexicon/lexicon.h>
#include <string.h>
#include <stdio.h>
#include <stddef.h>

typedef struct ASTNodeStructure ASTNode;
typedef enum
{
    AST_NUMBER,
    AST_VARIABLE,
    AST_UNARY_OPERATION,
    AST_BINARY_OPERATION,
    AST_ASSIGNMENT,
    AST_FUNCTION_CALL,
    AST_LIST
} ASTNodeType;

struct ASTNodeStructure
{
    ASTNodeType type;
    Object value;
    ASTNode *left;
    ASTNode *right;
    ASTNode *next;
    ASTNode **args;   // call arguments / list elements
    size_t nargs;

    ASTNode *(*makeNumberNode)(Object value);
    ASTNode *(*makeVariableNode)(Object name);
    ASTNode *(*makeUnaryNode)(Object operation, ASTNode *operand);
    ASTNode *(*makeBinaryNode)(Object operation, ASTNode *left, ASTNode *right);
};

//Constructors for the node
ASTNode *makeInitialTree();
ASTNode *makeNumberNode(Object value);
ASTNode *makeVariableNode(Object name);
ASTNode *makeUnaryNode(Object operation, ASTNode *operand);
ASTNode *makeBinaryNode(Object operation, ASTNode *left, ASTNode *right);
ASTNode *makeFunctionCallNode(Object name, ASTNode *arg1, ASTNode *arg2);
ASTNode *makeCallNode(Object name, ASTNode **args, size_t nargs);
ASTNode *makeListNode(ASTNode **items, size_t n);

//Parser API
ASTNode *parseProgram(Lexer *lexer);
ASTNode *parseTokens(Token *firstToken);
void printAST(ASTNode *node, int indent);
void printProgramAST(ASTNode *program);
#endif