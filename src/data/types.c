#include <data/types.h>

/*
strdup: duplicates string
@param s: source string to be duplicated into new memory
@returns pointer to duplicated string
*/
String strdup(const char *s)
{
    size_t len = strlen(s) + 1;
    String p = malloc(len);
    if (p != NULL) {
        memcpy(p, s, len);
    }
    return p;
}