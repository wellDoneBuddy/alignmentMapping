#pragma once

#include "defh.h"
#include "readWriteGZ.h"

#include <algorithm>

class readFile
{
public:
	readFile(PARAMETERS *parameters){
		this->parameters = parameters;
	}
	~readFile(){
	
	}

public:
	static bool readLine(std::vector<std::string> &line);
	static void openfile();
	static void closefile();

public:
	static PARAMETERS *parameters;

private:
	static short ftype;

	static char buffer[BUFFSIZE];

	static FILE *infp;
	static std::ifstream inf;
	static readWriteGZ rwgz;

};

