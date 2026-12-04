#include <io/file.h>

//Create a new file node / file tree
File openFile(String name, String mode)
{
    //Create a new file node
    File file = (File) malloc(sizeof(struct FileStructure));
    file->file = fopen(name, mode);
    file->name = name;
    file->mode = mode;
    file->content = NULL;
    file->addNode = addNode;
    file->moveToLatestFileNode = moveToLatestFileNode;
    file->moveToRootFileNode = moveToRootFileNode;
    file->getFileExtension = getFileExtension;
    file->readFromFile = readFromFile;
    file->writeToFile = writeToFile;
    file->includes = includes;
    
    if(strcmp(file->getFileExtension(file), (String) MTY_COMPILE_EXTENSION) != 0)
    {
        printf("'%s' is not a valid Mathy compile file.", file->name);
        free(file);
        return NULL;
    }

    if(file->file == NULL)
    {
        printf("Could not open '%s', it does not exist.", name);
        free(file);
        return NULL;
    }
    return file;
}

//Add file node to file tree
File addNode(File tree, File node)
{
    //Move to the latest file node
    tree = moveToLatestFileNode(tree);
    node->lastFile = tree;
    tree->nextFile = node;
    tree = tree->nextFile;
    return tree;
}

//Move to the latest file node
File moveToLatestFileNode(File tree)
{
    //Move to the latest node
    while(tree->nextFile != NULL)
    {
        tree = tree->nextFile;
    }

    return tree;
}

//Move back to root file node
File moveToRootFileNode(File tree)
{
    //Move to the root node
    while(tree->lastFile != NULL)
    {
        tree = tree->lastFile;
    }

    return tree;
}

//Get the extension of the file
String getFileExtension(File file)
{
    if (file == NULL || file->name == NULL)
    {
        return NULL;
    }

    //Look for the last extension indicator
    size_t extensionIndicatorIndex = 0;
    size_t index = 0;
    size_t nameLength = strlen(file->name);
    while((index < nameLength))
    {
        if(DOT_OPERATOR == file->name[index])
        {
            extensionIndicatorIndex = index;
        }

        index += 1;
    }

    size_t extensionLength = nameLength - extensionIndicatorIndex;
    String extension = (String) malloc(extensionLength + 1);
    if (extension == NULL)
    {
        return NULL;
    }

    memcpy(extension, file->name + extensionIndicatorIndex, extensionLength);
    extension[extensionLength] = '\0';
    return extension;
}

//Read from the file
// Read from the file safely
Object readFromFile(File file)
{
    if (file == NULL)
    {
        fprintf(stderr, "Error: Passed NULL File handle to readFromFile.\n");
        return NULL;
    }

    if (file->file == NULL)
    {
        fprintf(stderr, "Error: FILE pointer inside '%s' is NULL.\n", file->name ? (char *)file->name : "unknown");
        return NULL;
    }

    // Flush any pending writes before reading
    fflush(file->file);

    // Seek to end to measure size
    if (fseek(file->file, 0, SEEK_END) != 0)
    {
        perror("fseek SEEK_END failed");
        return NULL;
    }

    long size = ftell(file->file);
    if (size < 0)
    {
        perror("ftell failed");
        return NULL;
    }

    // Rewind back to start
    rewind(file->file);

    // Allocate memory (+1 for null terminator)
    String buffer = (String) malloc(size + 1);
    if (buffer == NULL)
    {
        perror("Failed to allocate read buffer");
        return NULL;
    }

    size_t bytesRead = 0;
    if (size > 0)
    {
        bytesRead = fread(buffer, 1, size, file->file);
    }
    buffer[bytesRead] = '\0';

    buffer = importMathyCode(buffer);

    file->content = (Object) buffer;

    return file->content;
}

//Imports any file inside %%include lines in mathy code
String importMathyCode(String buffer)
{

    String match = strstr(buffer, INCLUDE_LINE);
    if(match != NULL)
    {
        String fullInclude = match + strlen(INCLUDE_LINE);
        char fileToInclude[256];
        if(sscanf(fullInclude, "%255s", fileToInclude) == 1)
        {
            //Import the file
            printf("Importing %s\n", fileToInclude);
            File fileToImport = openFile(fileToInclude, "r");
            if (fileToImport == NULL)
            {
                fprintf(stderr, "Failed to open included file '%s'\n", fileToInclude);
                return NULL;
            }

            String importedFileContent = fileToImport->readFromFile(fileToImport);
            String endOfLine = strchr(fullInclude, '\n');
            if (endOfLine == NULL)
            {
                endOfLine = match + strlen(match);
            }
            else
            {
                endOfLine += 1;
            }

            size_t beforeLen = match - buffer;
            size_t importedLen = strlen((char *) importedFileContent);
            size_t afterLen = strlen((char *) endOfLine);

            String newBuffer = (String) malloc(beforeLen + importedLen + afterLen + 1);
            memcpy(newBuffer, buffer, beforeLen);
            memcpy(newBuffer + beforeLen, importedFileContent, importedLen);
            memcpy(newBuffer + beforeLen + importedLen, endOfLine, afterLen);
            newBuffer[beforeLen + importedLen + afterLen] = '\0';

            free(buffer);
            buffer = newBuffer;
        }
        else
        {
            printf("Found import but no file after\n");
        }
    }

    return buffer;
}

//Write to the file
Boolean writeToFile(File file, Object content)
{
    if(file->file == NULL)
    {
        printf("File '%s' was closed prematurely.", file->name);
        return false;
    }
    //Write the content to file
    fprintf(file->file, "%s", (char *) content);
    file->content = content;
    //Verify the content was written
    Object readContent = readFromFile(file);
    if (readContent == NULL || strcmp((char *) content, (char *) readContent) != 0)
    {
        //Failed to write the content
        printf("Failed to write to '%s'\n", file->name);
        return false;
    }

    return true;
}

//Checks if content includes line
Boolean includes(File file, String line)
{
    //Read content if needed
    if(file->content == NULL)
    {
        printf("Failed to check, file was not read.\n");
        return false;
    }

    //Get if content includes line
    return (strstr(file->content, line) != NULL);
}