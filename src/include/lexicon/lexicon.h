#ifndef __LEXICON__
#define __LEXICON__
#include <ctype.h>
#include <data/types.h>
#include <data/tokens.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct LexerStructure Lexer;
struct LexerStructure
{
    String content;
    Integer cursor;
    Token *tree;

    Token *(*nextToken)(Lexer *);
    Token *(*readInteger)(Lexer *);
};

//Initializes Lexer
Lexer *newLexer(String content);

//Gets next token using lexer
Token *nextToken(Lexer *lexer);

//Gets number from data derived from lexer
Token *readInteger(Lexer *lexer);

//Gets variable from data derived from lexer
Token *readVariable(Lexer *lexer);

//Skips whitespace
void skipWhitespace(Lexer *lexer);

//Tokenizes all remaining input and returns first real token
Token *tokenizeAll(Lexer *lexer);
#endif