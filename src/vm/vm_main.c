#include <vm/vm.h>
#include <compiler/compiler.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
    if (argc < 2)
    {
        printf("Mathy Execution Engine & VM (mathy)\n");
        printf("Usage: %s <file.mty | file.mtyc>\n", argv[0]);
        return 1;
    }

    const char *inputFile = argv[1];
    const char *dot = strrchr(inputFile, '.');

    // If given a source file (.mtyc), compile to temp or memory and run
    if (dot && strcmp(dot, ".mtyc") == 0)
    {
        char tempMty[512];
        snprintf(tempMty, sizeof(tempMty), "%s.tmp.mty", inputFile);
        if (!compileFileToBinary(inputFile, tempMty))
        {
            fprintf(stderr, "[mathy] Failed to compile '%s'\n", inputFile);
            return 1;
        }
        bool ok = runBinaryFile(tempMty);
        remove(tempMty);
        return ok ? 0 : 1;
    }

    // Direct binary execution of .mty file
    printf("[mathy] Running binary '%s'...\n", inputFile);
    bool ok = runBinaryFile(inputFile);
    return ok ? 0 : 1;
}

