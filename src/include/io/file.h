#ifndef __IO_FILE_H__
#define __IO_FILE_H__
#define INCLUDE_LINE "%%include"
#define FUNCTION_LINE "%%func"
#define RETURN_LINE "%%ret"
#define MTY_COMPILE_EXTENSION ".mtyc"
#define MTY_COMPILED_EXTENSION ".mty"
#include <data/types.h>
#include <lexicon/lexicon.h>
#include <data/tokens.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

typedef struct FileStructure *File;

struct FileStructure
{
    FILE *file;
    String name;
    String mode;
    Object content;

    File nextFile;
    File lastFile;

    File (*openFile)(String, String mode);
    File (*addNode)(File, File);
    File (*moveToLatestFileNode)(File);
    File (*moveToRootFileNode)(File);
    String (*getFileExtension)(File);

    Object (*readFromFile)(File);
    Boolean (*writeToFile)(File, Object);
    Boolean (*includes)(File, String);
};

//Create a new file node / file tree
File openFile(String name, String mode);

//Add file node to file tree
File addNode(File tree, File node);

//Move to the latest file node
File moveToLatestFileNode(File tree);

//Move back to root file node
File moveToRootFileNode(File tree);

//Get the extension of the file
String getFileExtension(File file);

//Read from the file
Object readFromFile(File file);

//Write to the file
Boolean writeToFile(File file, Object content);

//Checks if content includes line
Boolean includes(File file, String line);

//Imports any file inside %%include lines in mathy code
String importMathyCode(String buffer);

//Parses functions into lexer
String parseFunctionsWithLexer(String buffer);
#endif