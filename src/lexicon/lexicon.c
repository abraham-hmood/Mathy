#include <lexicon/lexicon.h>


//Initializes Lexer
Lexer *newLexer(String content)
{
    //Build a lexer
    Lexer *lexer = (Lexer *) calloc(1, sizeof(Lexer));
    if (lexer == NULL)
    {
        return NULL;
    }

    lexer->content = content;
    lexer->cursor = 0;
    lexer->tree = (Token *) calloc(1, sizeof(Token));
    if (lexer->tree == NULL)
    {
        free(lexer);
        return NULL;
    }

    lexer->nextToken = nextToken;
    lexer->readInteger = readInteger;
    return lexer;
}

//Gets next token using lexer
Token *nextToken(Lexer *lexer)
{
    if (lexer == NULL || lexer->content == NULL)
    {
        return NULL;
    }

    if (lexer->tree != NULL && lexer->tree->nextToken != NULL)
    {
        Token *latest = moveToLatestToken(lexer->tree);
        if (latest != NULL && latest->type == TOKEN_EOF)
        {
            return NULL;
        }
    }

    //Skip whitespaces
    skipWhitespace(lexer);

    //Avoid Token_EOF
    if(lexer->cursor >= strlen(lexer->content))
    {
        Token *eofToken = newToken(TOKEN_EOF, (String) "Token_EOF", (String) "");
        if (eofToken == NULL)
        {
            return NULL;
        }
        return addToken(lexer->tree, eofToken);
    }

    //Get current byte
    Byte byte = lexer->content[lexer->cursor];

    // Skip comments starting with '#' or '//'
    if (byte == '#' || (byte == '/' && lexer->content[lexer->cursor + 1] == '/'))
    {
        while (lexer->cursor < strlen(lexer->content) && lexer->content[lexer->cursor] != '\n')
        {
            lexer->cursor++;
        }
        return nextToken(lexer);
    }

    if(isdigit((unsigned char) byte))
    {
        //Read integer from lexer content
        return readInteger(lexer);
    }
    else if(isalpha((unsigned char) byte) || byte == '_')
    {
        //its a variable
        return readVariable(lexer);
    }

    lexer->cursor += 1;
    switch (byte)
    {
        case EQUALS_OPERATOR:
            return addToken(lexer->tree, newToken(OPERATOR, (String) "=", (String) "="));
        case PLUS_OPERATOR:
            return addToken(lexer->tree, newToken(OPERATOR, (String) "+", (String) "+"));
        case MINUS_OPERATOR:
            return addToken(lexer->tree, newToken(OPERATOR, (String) "-", (String) "-"));
        case STAR_OPERATOR:
            return addToken(lexer->tree, newToken(OPERATOR, (String) "*", (String) "*"));
        case LEFT_BRACKET:
            return addToken(lexer->tree, newToken(LBRACKET, (String) "[", (String) "["));
        case RIGHT_BRACKET:
            return addToken(lexer->tree, newToken(RBRACKET, (String) "]", (String) "]"));
        case LEFT_PARENTHESIS:
            return addToken(lexer->tree, newToken(LPAREN, (String) "(", (String) "("));
        case RIGHT_PARENTHESIS:
            return addToken(lexer->tree, newToken(RPAREN, (String) ")", (String) ")"));
        case NEW_LINE:
            return addToken(lexer->tree, newToken(NLINE, (String) "\n", (String) "\n"));
        case REMAINDER_OPERATOR:
            return addToken(lexer->tree, newToken(REMAINDER, (String) "%", (String) "%"));
        case SLASH_OPERATOR:
            return addToken(lexer->tree, newToken(SLASH, (String) "/", (String) "/"));
        case CARET_OPERATOR:
            return addToken(lexer->tree, newToken(OPERATOR, (String) "^", (String) "^"));
        case '<':
        {
            if (lexer->cursor < strlen(lexer->content) && lexer->content[lexer->cursor] == '=')
            {
                lexer->cursor++;
                return addToken(lexer->tree, newToken(OPERATOR, (String) "<=", (String) "<="));
            }
            return addToken(lexer->tree, newToken(OPERATOR, (String) "<", (String) "<"));
        }
        case '>':
        {
            if (lexer->cursor < strlen(lexer->content) && lexer->content[lexer->cursor] == '=')
            {
                lexer->cursor++;
                return addToken(lexer->tree, newToken(OPERATOR, (String) ">=", (String) ">="));
            }
            return addToken(lexer->tree, newToken(OPERATOR, (String) ">", (String) ">"));
        }
        case '!':
        {
            if (lexer->cursor < strlen(lexer->content) && lexer->content[lexer->cursor] == '=')
            {
                lexer->cursor++;
                return addToken(lexer->tree, newToken(OPERATOR, (String) "!=", (String) "!="));
            }
            printf("Unrecognized byte: !\n");
            return NULL;
        }
        case COMMA_OPERATOR:
            return addToken(lexer->tree, newToken(COMMA, (String) ",", (String) ","));
        default:
            printf("Unrecognized byte: %c\n", byte);
            return NULL;
    }

}

//Gets number from data derived from lexer
Token *readInteger(Lexer *lexer)
{
    if (lexer == NULL || lexer->content == NULL)
    {
        return NULL;
    }

    Integer start = lexer->cursor;
    Integer cursor = lexer->cursor;
    bool isDecimal = false;
    while((cursor < strlen(lexer->content)) && (isdigit((unsigned char) lexer->content[cursor]) || lexer->content[cursor] == '.'))
    {
        if (lexer->content[cursor] == '.')
        {
            isDecimal = true;
        }
        lexer->cursor += 1;
        cursor = lexer->cursor;
    }

    // Scientific notation: 1e-3, 2.5E+7.  The exponent sign belongs to the
    // literal, not to a following binary minus.
    if (cursor < strlen(lexer->content) &&
        (lexer->content[cursor] == 'e' || lexer->content[cursor] == 'E'))
    {
        Integer look = cursor + 1;
        if (look < strlen(lexer->content) &&
            (lexer->content[look] == '+' || lexer->content[look] == '-')) look++;
        if (look < strlen(lexer->content) && isdigit((unsigned char) lexer->content[look]))
        {
            isDecimal = true;
            cursor = look + 1;
            while (cursor < strlen(lexer->content) && isdigit((unsigned char) lexer->content[cursor])) cursor++;
            lexer->cursor = cursor;
        }
    }

    Integer length = lexer->cursor - start;
    String destination = (String) malloc(length + 1);
    if(destination == NULL)
    {
        printf("Failed to allocate memory for integer token.\n");
        return NULL;
    }

    memcpy(destination, lexer->content + start, length);
    destination[length] = '\0';
    enum DataType type = isDecimal ? DECIMAL : INTEGER;
    return addToken(lexer->tree, newToken(type, destination, destination));
}

//Gets variable from data derived from lexer
Token *readVariable(Lexer *lexer)
{
    if (lexer == NULL || lexer->content == NULL)
    {
        return NULL;
    }

    Integer start = lexer->cursor;
    Integer cursor = lexer->cursor;
    while((cursor < strlen(lexer->content)) && (isalnum((unsigned char) lexer->content[cursor]) || lexer->content[cursor] == '_'))
    {
        lexer->cursor += 1;
        cursor = lexer->cursor;
    }

    Integer length = lexer->cursor - start;
    String destination = (String) malloc(length + 1);
    if(destination == NULL)
    {
        printf("Failed to allocate memory for variable token.\n");
        return NULL;
    }
    memcpy(destination, lexer->content + start, length);
    destination[length] = '\0';
    return addToken(lexer->tree, newToken(VARIABLE, destination, destination));
}

//Skip whitespaces
void skipWhitespace(Lexer *lexer)
{
    if (lexer == NULL || lexer->content == NULL)
    {
        return;
    }

    Integer cursor = lexer->cursor;
    while((cursor < strlen(lexer->content)) && (lexer->content[cursor] == SPACE))
    {
        lexer->cursor += 1;
        cursor = lexer->cursor;
    }
}

//Tokenizes all remaining input and returns first real token
Token *tokenizeAll(Lexer *lexer)
{
    if (lexer == NULL)
    {
        return NULL;
    }

    Token *token = lexer->nextToken(lexer);
    while (token != NULL && token->type != TOKEN_EOF)
    {
        token = lexer->nextToken(lexer);
    }

    if (lexer->tree != NULL)
    {
        return lexer->tree->nextToken;
    }
    return NULL;
}