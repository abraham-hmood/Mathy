#ifndef __TREE__
#define __TREE__
#include <data/types.h>
#include <data/tokens.h>
#include <lexicon/lexicon.h>
#include <string.h>
#include <stdio.h>

typedef struct ASTNodeStructure ASTNode;
typedef enum
{
    AST_NUMBER,
    AST_VARIABLE,
    AST_UNARY_OPERATION,
    AST_BINARY_OPERATION,
    AST_ASSIGNMENT,
    AST_FUNCTION_CALL
} ASTNodeType;

struct ASTNodeStructure
{
    ASTNodeType type;
    Object value;
    ASTNode *left;
    ASTNode *right;
    ASTNode *next;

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

//Parser API
ASTNode *parseProgram(Lexer *lexer);
ASTNode *parseTokens(Token *firstToken);
void printAST(ASTNode *node, int indent);
void printProgramAST(ASTNode *program);
#endif