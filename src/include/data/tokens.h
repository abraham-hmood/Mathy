#ifndef __DATA_TOKENS__
#define __DATA_TOKENS__
#include <data/types.h>
#include <stdlib.h>
typedef struct TokenStructure Token;
struct TokenStructure
{
    enum DataType type;
    Object tokenKey;
    Object tokenValue;
    Token *nextToken;
    Token *lastToken;

    Token *(*newToken)(enum DataType, Object, Object);
    Token *(*addToken)(Token *, Token *);
    Token *(*moveToLatestToken)(Token *);
    Token *(*moveToRootToken)(Token *);
};

//Create the token tree with a root node
Token *newToken(enum DataType type, Object tokenKey, Object tokenValue);

//Add token to token tree
Token *addToken(Token *tree, Token *node);

//Move to latest token in tree
Token *moveToLatestToken(Token *tree);

//Move to root token in tree
Token *moveToRootToken(Token *tree);
#endif