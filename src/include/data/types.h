#ifndef __DATA_TYPES__
#define __DATA_TYPES__

#define DOT_OPERATOR '.'
#define REMAINDER_OPERATOR '%'
#define EQUALS_OPERATOR '='
#define PLUS_OPERATOR  '+'
#define MINUS_OPERATOR  '-'
#define STAR_OPERATOR  '*'
#define SLASH_OPERATOR  '/'
#define CARET_OPERATOR  '^'
#define COMMA_OPERATOR  ','
#define LEFT_BRACKET  '['
#define RIGHT_BRACKET  ']'
#define LEFT_PARENTHESIS  '('
#define RIGHT_PARENTHESIS  ')'
#define NEW_LINE  '\n'
#define END_OF_FILE  '\0'
#define SPACE ' '

#include <stdbool.h>
#include <stddef.h>
#include <string.h>
#include <stdlib.h>
enum DataType
{
    INTEGER, DECIMAL, OPERATOR, LBRACKET, RBRACKET, LPAREN, RPAREN, NLINE, TOKEN_EOF, VARIABLE, REMAINDER, SLASH, COMMA
};


typedef size_t Integer;
typedef float Decimal;
typedef void* Object;
typedef char* String;
typedef char Byte;
typedef bool Boolean;

/*
strdup: duplicates string
@param s: source string to be duplicated into new memory
@returns pointer to duplicated string
*/
String strdup(const char *s);
#endif