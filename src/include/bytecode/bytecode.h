#ifndef __BYTECODE_H__
#define __BYTECODE_H__

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#define MATHY_MAGIC 0x4D545901 // 'M' 'T' 'Y' 0x01

typedef enum
{
    OP_NOP = 0x00,
    OP_PUSH_NUM = 0x01,     // [8 bytes double]
    OP_LOAD_VAR = 0x02,     // [uint16_t len, chars...]
    OP_STORE_VAR = 0x03,    // [uint16_t len, chars...]
    OP_ADD = 0x04,          // pops 2, adds
    OP_SUB = 0x05,          // pops 2, subtracts
    OP_MUL = 0x06,          // pops 2, multiplies
    OP_DIV = 0x07,          // pops 2, divides
    OP_MOD = 0x08,          // pops 2, remainder
    OP_POW = 0x09,          // pops 2, power
    OP_NEG = 0x0A,          // pops 1, negates
    OP_EQUATE = 0x0B,       // pops 2 (LHS, RHS), defines equation LHS == RHS
    OP_DIFF = 0x0C,         // pops 1 (expr), [uint16_t var_len, chars...] differentiates
    OP_INTEG = 0x0D,        // pops 1 (expr), [uint16_t var_len, chars...] integrates
    OP_SOLVE_ALL = 0x0E,    // solves all equations / resolves variable dependencies
    OP_PRINT_ENV = 0x0F,    // prints all variables and solved values

    // Exact-arithmetic CAS extensions -------------------------------------
    OP_PUSH_EXACT = 0x10,   // [uint16_t len, chars...] exact literal (3, 1/3, 0.25)
    OP_MAKE_LIST  = 0x11,   // [uint16_t count] pops count values into a list
    OP_CALL       = 0x12,   // [uint16_t len name][uint8_t argc] builtin/function call
    OP_PRINT      = 0x13,   // pops one value and prints it
    OP_POP        = 0x14,   // discards the top of the stack
    OP_MAKE_REL   = 0x15,   // pops rhs,lhs and pushes lhs = rhs as a value
    OP_MAKE_REL_OP = 0x16,  // [uint16_t len op] pops rhs,lhs and pushes lhs op rhs

    OP_HALT = 0xFF          // terminates VM
} OpCode;

typedef struct
{
    uint8_t *bytes;
    size_t size;
    size_t capacity;
} ByteBuffer;

ByteBuffer *newByteBuffer();
void freeByteBuffer(ByteBuffer *bb);
void emitByte(ByteBuffer *bb, uint8_t byte);
void emitDouble(ByteBuffer *bb, double val);
void emitString(ByteBuffer *bb, const char *str);
uint8_t readByte(const uint8_t *bytes, size_t *ip);
double readDouble(const uint8_t *bytes, size_t *ip);
char *readString(const uint8_t *bytes, size_t *ip);

bool saveBytecode(ByteBuffer *bb, const char *filename);
ByteBuffer *loadBytecode(const char *filename);

#endif

