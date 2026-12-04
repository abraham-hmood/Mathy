#ifndef __COMPILER_H__
#define __COMPILER_H__

#include <tree/tree.h>
#include <bytecode/bytecode.h>
#include <stdbool.h>

ByteBuffer *compileAST(ASTNode *program);
bool compileFileToBinary(const char *sourceFile, const char *binaryFile);

#endif

