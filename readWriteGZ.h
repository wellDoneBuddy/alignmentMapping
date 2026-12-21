/*
 * @kangkang
 */
#ifndef _READ_WRITE_GZ_H_
#define _READ_WRITE_GZ_H_

#include <iostream>
#include "zlib.h"
#include <vector>
#include <string>


class readWriteGZ{
      
public:
       readWriteGZ(){
           buf = new char[BUF_SIZE];
       }
       ~readWriteGZ(){
           delete [] buf;
           content.clear();
       }

public:
       void setContent(const std::vector<std::string> &);
       std::vector<std::string> getContent();
       void print() const;

public:    
       bool openInGZ(const std::string &);
       bool readGZLine(std::string &);
       void closeInGZ();
       bool openOutGZ(const std::string &);
       void writeGZLine(const std::string &);
       void closeOutGZ();
       void writeGZ(const std::string &);
       std::vector<std::string> readGZ(const std::string &);

private:
       const static int BUF_SIZE = 2049;
       char* buf;
       std::vector<std::string> content;  
       gzFile gi,go;
};

#endif
