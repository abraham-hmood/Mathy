#include <bytecode/bytecode.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

ByteBuffer *newByteBuffer()
{
    ByteBuffer *bb = (ByteBuffer *) malloc(sizeof(ByteBuffer));
    if (!bb) return NULL;
    bb->capacity = 128;
    bb->size = 0;
    bb->bytes = (uint8_t *) malloc(bb->capacity);
    return bb;
}

void freeByteBuffer(ByteBuffer *bb)
{
    if (bb)
    {
        if (bb->bytes) free(bb->bytes);
        free(bb);
    }
}

static void ensureCapacity(ByteBuffer *bb, size_t additional)
{
    if (bb->size + additional > bb->capacity)
    {
        while (bb->size + additional > bb->capacity)
        {
            bb->capacity *= 2;
        }
        bb->bytes = (uint8_t *) realloc(bb->bytes, bb->capacity);
    }
}

void emitByte(ByteBuffer *bb, uint8_t byte)
{
    ensureCapacity(bb, 1);
    bb->bytes[bb->size++] = byte;
}

void emitDouble(ByteBuffer *bb, double val)
{
    ensureCapacity(bb, sizeof(double));
    memcpy(bb->bytes + bb->size, &val, sizeof(double));
    bb->size += sizeof(double);
}

void emitString(ByteBuffer *bb, const char *str)
{
    uint16_t len = str ? (uint16_t) strlen(str) : 0;
    ensureCapacity(bb, sizeof(uint16_t) + len);
    memcpy(bb->bytes + bb->size, &len, sizeof(uint16_t));
    bb->size += sizeof(uint16_t);
    if (len > 0)
    {
        memcpy(bb->bytes + bb->size, str, len);
        bb->size += len;
    }
}

uint8_t readByte(const uint8_t *bytes, size_t *ip)
{
    return bytes[(*ip)++];
}

double readDouble(const uint8_t *bytes, size_t *ip)
{
    double val;
    memcpy(&val, bytes + *ip, sizeof(double));
    *ip += sizeof(double);
    return val;
}

char *readString(const uint8_t *bytes, size_t *ip)
{
    uint16_t len;
    memcpy(&len, bytes + *ip, sizeof(uint16_t));
    *ip += sizeof(uint16_t);
    char *str = (char *) malloc(len + 1);
    if (len > 0)
    {
        memcpy(str, bytes + *ip, len);
        *ip += len;
    }
    str[len] = '\0';
    return str;
}

bool saveBytecode(ByteBuffer *bb, const char *filename)
{
    FILE *f = fopen(filename, "wb");
    if (!f)
    {
        perror("Failed to open file for writing bytecode");
        return false;
    }

    uint32_t magic = MATHY_MAGIC;
    fwrite(&magic, sizeof(uint32_t), 1, f);

    uint32_t byteSize = (uint32_t) bb->size;
    fwrite(&byteSize, sizeof(uint32_t), 1, f);

    if (bb->size > 0)
    {
        fwrite(bb->bytes, 1, bb->size, f);
    }

    fclose(f);
    return true;
}

ByteBuffer *loadBytecode(const char *filename)
{
    FILE *f = fopen(filename, "rb");
    if (!f)
    {
        fprintf(stderr, "Failed to open bytecode file '%s'\n", filename);
        return NULL;
    }

    uint32_t magic = 0;
    if (fread(&magic, sizeof(uint32_t), 1, f) != 1 || magic != MATHY_MAGIC)
    {
        fprintf(stderr, "Error: '%s' is not a valid Mathy binary file.\n", filename);
        fclose(f);
        return NULL;
    }

    uint32_t byteSize = 0;
    if (fread(&byteSize, sizeof(uint32_t), 1, f) != 1)
    {
        fclose(f);
        return NULL;
    }

    ByteBuffer *bb = (ByteBuffer *) malloc(sizeof(ByteBuffer));
    bb->size = byteSize;
    bb->capacity = byteSize;
    bb->bytes = (uint8_t *) malloc(byteSize);
    if (fread(bb->bytes, 1, byteSize, f) != byteSize)
    {
        fprintf(stderr, "Error: Incomplete bytecode file.\n");
        free(bb->bytes);
        free(bb);
        fclose(f);
        return NULL;
    }

    fclose(f);
    return bb;
}

