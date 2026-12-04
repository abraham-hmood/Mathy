#include <data/tokens.h>


//Create the token tree with a root node
Token *newToken(enum DataType type, Object tokenKey, Object tokenValue)
{
    Token *token = (Token *) calloc(1, sizeof(Token));
    if (token == NULL)
    {
        return NULL;
    }

    token->type = type;
    token->tokenKey = tokenKey;
    token->tokenValue = tokenValue;

    token->newToken = newToken;
    token->addToken = addToken;
    token->moveToLatestToken = moveToLatestToken;
    token->moveToRootToken = moveToRootToken;
    return token;
}

//Add token to token tree
Token *addToken(Token *tree, Token *node)
{
    if (tree == NULL || node == NULL)
    {
        return tree;
    }

    Token *latest = moveToLatestToken(tree);
    node->lastToken = latest;
    latest->nextToken = node;
    return node;
}

//Move to latest token in tree
Token *moveToLatestToken(Token *tree)
{
    while(tree != NULL && tree->nextToken != NULL)
    {
        tree = tree->nextToken;
    }

    return tree;
}

//Move to root token in tree
Token *moveToRootToken(Token *tree)
{
    while(tree != NULL && tree->lastToken != NULL)
    {
        tree = tree->lastToken;
    }

    return tree;
}