#include "readFile.h"


PARAMETERS* readFile::parameters = NULL;
FILE * readFile::infp = NULL;
std::ifstream readFile::inf;
readWriteGZ readFile::rwgz;
short readFile::ftype = 0;
char readFile::buffer[BUFFSIZE];


void readFile::openfile(){
     bool isfe = false;
	std::string line;
	if (parameters->inputFile.find(".gz") == std::string::npos){
		inf.open(parameters->inputFile.c_str());	
		if (!inf){
			emessage("can't open fasta or fastq file", 0);
		}
		std::getline(inf, line);
		if (line.size() != 0){
			if (line[0] == '@'){
				ftype = 1;
			}
			else if (line[0] == '>'){
				ftype = 2;
			}
			else{
				isfe = true;
			}
		}
		else{
			isfe = true;
		}
		inf.seekg(0, std::ios::beg);
		infp = fopen(parameters->inputFile.c_str(), "r");
	}
	else{
		rwgz.openInGZ(parameters->inputFile);
		rwgz.readGZLine(line);
		if (line.size() != 0){
			if (line[0] == '@'){
				ftype = 3;
			}
			else if (line[0] == '>'){
				ftype = 4;
			}
			else{
				isfe = true;
			}
		}
		else{
			isfe = true;
		}
		rwgz.closeInGZ();
		rwgz.openInGZ(parameters->inputFile);
	}
	if (isfe){
		emessage("FASTA | FASTQ File Format Error", 3);
	}
}

bool readFile::readLine(std::vector<std::string> &line){

	line.assign(4, "");

	int len; 

	switch (ftype){

		/*
	case 1:
		if (inf.eof()){
			return false;
		}
		std::getline(inf, line[0]);
		if (line[0].size() == 0)
			return false;
		std::getline(inf, line[1]);
		std::getline(inf, line[2]);
		std::getline(inf, line[3]);
		break;

	case 2:
		if (inf.eof()){
			return false;
		}
		std::getline(inf, line[0]);
		if (line[0].size() == 0)
			return false;
		std::getline(inf, line[1]);
		break;
		//*/
		//*
	case 1:
		if (feof(infp)){
			return false;
		}
		buffer[0] = '\0';
		fgets(buffer, sizeof(buffer), infp);
		len = strlen(buffer);
		if (len == 0 || len == 1)
			return false;
		buffer[len - 1] = '\0';
		line[0] = buffer;
		fgets(buffer, sizeof(buffer), infp);
		buffer[strlen(buffer) - 1] = '\0';
		line[1] = buffer;
		fgets(buffer, sizeof(buffer), infp);
		buffer[strlen(buffer) - 1] = '\0';
		line[2] = buffer;
		fgets(buffer, sizeof(buffer), infp);
		buffer[strlen(buffer) - 1] = '\0';
		line[3] = buffer;
		break;

	case 2:
		if (feof(infp)){
			return false;
		}
		buffer[0] = '\0';
		fgets(buffer, sizeof(buffer), infp);
		len = strlen(buffer);
		if (len == 0 || len == 1)
			return false;
		buffer[len - 1] = '\0';
		line[0] = buffer;
		fgets(buffer, sizeof(buffer), infp);
		buffer[strlen(buffer) - 1] = '\0';
		line[1] = buffer;
		break;
		//*/


	case 3:
		if (!rwgz.readGZLine(line[0])  || line[0].size() == 0){
			return false;
		}
		rwgz.readGZLine(line[1]);
		rwgz.readGZLine(line[2]);
		rwgz.readGZLine(line[3]);
		for (int i = 0; i < 4; i++){
			line[i].resize(line[i].size() - 1);
		}
		break;

	case 4:
		if (!rwgz.readGZLine(line[0]) || line[0].size() == 0){
			return false;
		}
		rwgz.readGZLine(line[1]);
		for (int i = 0; i < 2; i++){
			line[i].resize(line[i].size() - 1);
		}
		break;

	default:
		return false;

	}

	std::transform(line[1].begin(), line[1].end(), line[1].begin(), toupper);

	return true;
}

void readFile::closefile(){
	rwgz.closeInGZ();
	inf.close();
	if (infp != NULL)
		fclose(infp);
}
