/*
* @kangkang
*/


#include "readWriteGZ.h"

#include <cstdlib>


bool readWriteGZ::openInGZ(const std::string &ifile){
	gi = gzopen(ifile.c_str(), "rb");
	if (!gi){
		std::cerr << "ERROR : can't open file " << ifile << std::endl;
		exit(0);
	}
	return true;
}

bool readWriteGZ::readGZLine(std::string &out){
	out = "";
	buf[0] = '\0';
	buf[BUF_SIZE - 1] = '\0';
	if (!gzeof(gi)){
		gzgets(gi, buf, BUF_SIZE - 1);
		out = buf;
		return true;
	}
	return false;
}

void readWriteGZ::closeInGZ(){
	gzclose(gi);
}

bool readWriteGZ::openOutGZ(const std::string &ofile){
	go = gzopen(ofile.c_str(), "wb");
	if (!go){
		std::cerr << "ERROR : can't open file " << ofile << std::endl;
		exit(0);
	}
	return true;
}

void readWriteGZ::writeGZLine(const std::string &in){
	gzwrite(go, in.c_str(), in.size());
}

void readWriteGZ::closeOutGZ(){
	gzclose(go);
}

std::vector<std::string> readWriteGZ::readGZ(const std::string &ifile){
	std::string temp;
	content.clear();
	if (openInGZ(ifile)){
		while (readGZLine(temp)){
			content.push_back(temp);
		}
		closeInGZ();
	}
	return content;
}

void readWriteGZ::writeGZ(const std::string &ofile){
	if (openOutGZ(ofile)){
		std::vector< std::string >::iterator itt;
		for (itt = content.begin(); itt != content.end(); ++itt){
			std::string temp = *itt + "\n";
			writeGZLine(temp);
		}
		closeOutGZ();
	}
}

void readWriteGZ::print() const{
	std::vector< std::string >::const_iterator itt;
	for (itt = content.begin(); itt != content.end(); ++itt){
		std::cout << *itt;
	}
}

void readWriteGZ::setContent(const std::vector<std::string> &content){
	this->content = content;
}

std::vector<std::string> readWriteGZ::getContent(){
	return this->content;
}
