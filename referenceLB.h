#pragma once

#include <map>
#include <string>
#include <fstream>
#include <queue>

#include "multithreading.h"

#include "defh.h"
#include "buildIndex.h"
#include "writeFile.h"



typedef struct {
	std::string *allstr;
	std::vector< BSDTS > *reflen;
	std::vector< BSDTS > *chromlen;
	std::vector<std::string> *chromname;
	BSDTS index;

	PARAMETERS *par;
}loadInfo;

static CUT_THREADPROC loadThread(void* lpParameter){
	loadInfo *t = (loadInfo *)lpParameter;

	std::string chrom = "", nextCh = "";

	std::string line = "";
	BSDTS ij = 0; 
	BSDTS kk = 0, kj;
	std::string str;
	size_t pos;

	while (ij < t->allstr->size()){

		str = "";
		if (nextCh != chrom){
			chrom = nextCh;
		}

		while (true){

			if (ij >= t->allstr->size()){
				break;
			}

			pos = t->allstr->find('\n', ij);
			if (pos != std::string::npos){
				line = t->allstr->substr(ij, pos - ij);
				ij = ij + line.size() + 1;
			}
			else{
				line = t->allstr->substr(ij);
				ij += line.size();
			}


			if (line.size() == 0) continue;
			if (line[0] == '>' && chrom == ""){
				chrom = line.substr(1);
				nextCh = chrom;
			}
			else if (line[0] == '>'){
				nextCh = line.substr(1);
				break;
			}
			else{
				str += line;
			}

		}

		if (str.size() == 0){
			continue;
		}
		if (str.size() < t->par->mlen){
			emessage("genomics < seed and mlen", 3);
		}

		std::transform(str.begin(), str.end(), str.begin(), toupper);


		for (kj = 0; kj < str.size(); kj++){
			(t->allstr)->at(kk++) = str[kj];
		}
		

		(*t->reflen).push_back(str.size());

		(*t->chromname).push_back(chrom);

		(*t->chromlen).push_back(t->index);

		t->index += str.size();

	}

	(*t->chromlen).push_back(t->index);

	t->allstr->resize(t->index);

	CUT_THREADEND;

}

class referenceGenomics{

public :
	void loadLibrary(std::string &file, PARAMETERS *par){

		CountTime ctm;
		ctm.begin();


		refgenomecis.clear();
		reflen.clear();
		chromlen.clear();

		buildIndex::initSeed(par, refToLen);
		tlens = std::pow(4, par->seed);


		FILE *p = fopen(file.c_str(), "r");
		if (p == NULL)
		{
			emessage("Can't Find Reference", 1);
		}
		char buf[1025];
		while (!feof(p))
		{
			memset(buf, 0, sizeof(buf));
			int rc = fread(buf, sizeof(char), sizeof(buf)-1, p);
			refgenomecis += buf;
		}
		fclose(p);


		loadInfo loadinfo;
		loadinfo.index = 0;
		loadinfo.allstr = &refgenomecis;
		loadinfo.chromlen = &chromlen;
		loadinfo.chromname = &chromname;
		loadinfo.reflen = &reflen;
		loadinfo.par = par;
		CUTThread wThead = cutStartThread(loadThread, &loadinfo);


		buildIndex::nloadLibrary(par);


		cutEndThread(wThead);


		if (refToLen == 0 || refToLen != loadinfo.index){
			emessage("0 GENOMICS", 5);
		}



		ctm.end();

	}

	void destrory(PARAMETERS *par){
		buildIndex::ndestroy(par);
	}


public:

	std::string refgenomecis;
	std::vector< BSDTS > reflen;
	std::vector< BSDTS > chromlen;
	std::vector<std::string> chromname;

	BSDTS refToLen;

	unsigned int tlens;
};

