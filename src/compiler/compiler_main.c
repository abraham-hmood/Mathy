#include <compiler/compiler.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
    if (argc < 2)
    {
        printf("Mathy Compiler (mathyc)\n");
        printf("Usage: %s <source.mtyc> [output.mty]\n", argv[0]);
        return 1;
    }

    const char *inputFile = argv[1];
    char outputFile[512];

    if (argc >= 3)
    {
        strncpy(outputFile, argv[2], sizeof(outputFile) - 1);
        outputFile[sizeof(outputFile) - 1] = '\0';
    }
    else
    {
        strncpy(outputFile, inputFile, sizeof(outputFile) - 1);
        char *dot = strrchr(outputFile, '.');
        if (dot && strcmp(dot, ".mtyc") == 0)
        {
            strcpy(dot, ".mty");
        }
        else
        {
            strncat(outputFile, ".mty", sizeof(outputFile) - strlen(outputFile) - 1);
        }
    }

    printf("[mathyc] Compiling '%s' -> '%s'...\n", inputFile, outputFile);
    bool ok = compileFileToBinary(inputFile, outputFile);
    if (ok)
    {
        printf("[mathyc] Successfully compiled to '%s'.\n", outputFile);
        return 0;
    }
    else
    {
        fprintf(stderr, "[mathyc] Compilation failed.\n");
        return 1;
    }
}

