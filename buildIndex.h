#pragma once

#include "defh.h"

#include <map>
#include <bitset>
#include <algorithm>

#include "eddp.h"

//#include "fmIndex.h"
//#include "hashtb.hpp"
//#include "bwt.hpp"



class buildIndex
{

public:
	buildIndex(){
		
	}
	~buildIndex(){
	
	}

	void stat();


	static void initSeed(PARAMETERS *par, BSDTS len){
		if (par->seed == 0){
			par->seed = int(std::log10(len + 1) * MRATE + 0.5);
		}
		if (par->seed < par->seeddown){
			par->seed = par->seeddown;
		}
		if (par->seed > par->seedup){
			par->seed = par->seedup;
		}

		if (par->mlen == 0){
			par->mlen = std::log10(len + 1) * CLEN;
		}
		if (par->mlen < par->mlendown){
			par->mlen = par->mlendown;
		}

		if (par->seed > par->mlen){
			emessage("SEED Large than MinLen", 5);
		}
	}




	static void reverseStr(std::string &tstr, bool flag, std::string &ttstr){

		ttstr = tstr;
		int len = tstr.size();

		if (flag){
			for (int k = 0; k < len; k++){
				switch (tstr[k]){
				case 'A':
				case 'a':
					ttstr[len - k - 1] = 'T';
					break;
				case 'T':
				case 't':
					ttstr[len - k - 1] = 'A';
					break;
				case 'C':
				case 'c':
					ttstr[len - k - 1] = 'G';
					break;
				case 'G':
				case 'g':
					ttstr[len - k - 1] = 'C';
					break;
				default:
					break;
				}
			}
		}
		else{
			for (int k = 0; k < len; k++){
				switch (tstr[k]){
				case 'A':
				case 'a':
					ttstr[len - k - 1] = 'U';
					break;
				case 'U':
				case 'u':
					ttstr[len - k - 1] = 'A';
					break;
				case 'C':
				case 'c':
					ttstr[len - k - 1] = 'G';
					break;
				case 'G':
				case 'g':
					ttstr[len - k - 1] = 'C';
					break;
				default:
					break;
				}
			}
		}

	}


	template<typename TP>
	static bool nhashcode(const std::string &key, BSDTS begin, BSDTS end, TP &tk){

		tk = 0;
		for (BSDTS j = begin; j < end; j++){
			switch (key[j])
			{
			case 'A':
			case 'a':
				tk <<= 2;
				tk |= 0;
				break;
			case 'T':
			case 't':
			case 'U':
			case 'u':
				tk <<= 2;
				tk |= 1;
				break;
			case 'C':
			case 'c':
				tk <<= 2;
				tk |= 2;
				break;
			case 'G':
			case 'g':
				tk <<= 2;
				tk |= 3;
				break;
			default:
				return false;
				break;
			}
		}


		/*
		std::string key = "";
		TP mask = 3;
		for (unsigned int j = 0; j < len; j++){
		switch (mask & tk)
		{
		case 0:
		key = 'A' + key;
		tk >>= 2;
		break;
		case 1:
		if (par->type)
		key = 'T' + key;
		else
		key = 'U' + key;
		tk >>= 2;
		break;
		case 2:
		key = 'C' + key;
		tk >>= 2;
		break;
		case 3:
		key = 'G' + key;
		tk >>= 2;
		break;
		default:
		break;
		}
		}
		return key;
		*/


#ifdef DEBUG
		HSPS t = 0;
		t = std::pow(4, par->seed);
		if (tk < 0 || tk > t){
			std::cout << key << std::endl;
			std::cout << t << "\t" << tk << std::endl;
			std::cout << std::bitset<sizeof(HSPS)* 8>(tk) << std::endl;
			std::cout << std::bitset<sizeof(HSPS)* 8>(t) << std::endl;
			emessage("KEY OUT RANGE", 8);
		}
#endif

		return true;
	}

	static void ngenerate(std::vector<unsigned int> **Table, int seed){
		unsigned int number = (unsigned int)(std::pow(4, seed));
		*Table = new std::vector<unsigned int>[number];
	}


	static void ngenerate(BSDTS ***Table, int seed){
		unsigned int number = (unsigned int)(std::pow(4, seed));
		*Table = (BSDTS **)xwb_malloc(*Table, number * sizeof(BSDTS*));
		for (unsigned int i = 0; i < number; i++){
			(*Table)[i] = (BSDTS*)xwb_calloc((*Table)[i], 1, sizeof(BSDTS));
		}
	}


	static void nstat(BSDTS ***hashTable, const std::string& str){

		HSPS tk;

		int step = par->seed / DIVD;

		for (BSDTS i = 0; i < str.size() - par->seed + 1; i += step){
			if (nhashcode(str, i, i + par->seed, tk)){


				(*hashTable)[tk][0]++;


			}

		}

	}

	static void ninit(BSDTS ***Table, int seed){
		unsigned int number = (unsigned int)(std::pow(4, seed));
		for (unsigned int i = 0; i < number; i++){
			if ((*Table)[i][0] != 0){
				(*Table)[i] = (BSDTS*)xwb_realloc((*Table)[i], ((*Table)[i][0] + 1) * sizeof(BSDTS));
				(*Table)[i][0] = 0;
			}
		}
	}


#define countATCG(base, cr)	switch (cr)\
	{\
case 'C':\
case 'c':\
	base[0]++; \
	break; \
case 'A':\
case 'a':\
	base[1]++; \
	break; \
case 'G':\
case 'g':\
	base[2]++; \
	break; \
default:\
	base[3]++; \
	break; \
}


	static void ncluster(BSDTS ***hashTable, BSDTS index, const std::string& str){

		HSPS tk;

		int step = par->seed / DIVD;

		for (BSDTS i = 0; i < str.size() - par->seed + 1; i += step){
			if (nhashcode(str, i, i + par->seed, tk)){

				(*hashTable)[tk][0]++;
				(*hashTable)[tk][(*hashTable)[tk][0]] = index + i;

			}

		}

	}


#define chTbit(X, tk) 	switch (X){\
case 'A':case 'a':\
	tk <<= 2; tk |= 0; break;\
case 'T':case 't':case 'U':case 'u':\
	tk <<= 2;tk |= 1;break;\
case 'C':case 'c':\
	tk <<= 2;tk |= 2;break;\
case 'G':case 'g':\
	tk <<= 2;tk |= 3;break;\
default:break;}


	static void seedMap2(const std::string& str, const PARAMETERS *parameters, std::vector< std::pair<BSDTS, int> >&list){

		int j, l;
		HSPS tk;
		BSDTS* it;
		char tc;

		int sumd = 0;


#if WITHERROR == 0

		//*correct
		for (l = 0; l < str.size() - par->seed + 1 && l < MAXLEN; l++){
			buildIndex::nhashcode(str, l, l + par->seed, tk);
			it = par->nnhashTable[tk];
			if (it != NULL){
				for (j = 0; j < it[0]; j++){
						list.push_back(std::make_pair(it[j + 1], l));
				}
			}

		}
		//*/

#endif

	}



	static void nsaveLibrary(BSDTS*** hashTable, short seed){

		unsigned int number = (unsigned int)(std::pow(4, seed));


		double mu = 0, segma = 0;
		unsigned int counter = 0, maxc = 0;
		for (unsigned int i = 0; i < number; i++){
			if ((*hashTable)[i][0] != 0){
				mu += (*hashTable)[i][0];
				counter++;
				if ((*hashTable)[i][0] > maxc){
					maxc = (*hashTable)[i][0];
				}
			}
		}
		mu /= counter;
		unsigned int *carray = new unsigned int[maxc + 1];
		memset(carray, 0, (maxc + 1) * sizeof(unsigned int));
		for (unsigned int i = 0; i < number; i++){
			if ((*hashTable)[i][0] != 0){
				segma += ((*hashTable)[i][0] - mu) * ((*hashTable)[i][0] - mu);
				carray[(*hashTable)[i][0]] ++;
			}
		}
		segma = std::sqrt(segma / counter);


		std::ofstream ofs1(estring_replace(par->inputFile, ".", ".msh").c_str());
		if (!ofs1){
			emessage("Can't Save Library", 1);
		}
		ofs1 << mu << std::endl;
		ofs1 << segma << std::endl;
		ofs1 << maxc + 1 << std::endl;
		for (unsigned int i = 0; i < maxc + 1; i++){
			ofs1 << carray[i] << std::endl;
		}
		ofs1.close();
		delete[] carray;


		std::ofstream ofs(estring_replace(par->inputFile, ".", ".clib").c_str(), std::ios::binary);
		if (!ofs){
			emessage("Can't Save Library", 1);
		}

		int version = Lversion;
		ofs.write((char *)&(version), sizeof(version));

		unsigned int tn = (unsigned int)(std::pow(4, seed));
		ofs.write((char *)&(tn), sizeof(tn));

		unsigned int *eachCt = new unsigned int[tn];
		for (unsigned int it = 0; it < tn; it++){
			eachCt[it] = (*hashTable)[it][0];
		}
		ofs.write((char *)eachCt, sizeof(unsigned int)* tn);

		for (unsigned int it = 0; it < tn; it++){
			if (eachCt[it] > 0)
				ofs.write((char *)((*hashTable)[it] + 1), sizeof(BSDTS)* eachCt[it]);
		}

		ofs.write((char *)&(seed), sizeof(seed));

		delete[]eachCt;
		ofs.close();



		for (unsigned int i = 0; i < number; i++){
			FREEMEMORYC((*hashTable)[i]);
		}
		FREEMEMORYC(*hashTable);
		*hashTable = NULL;


	}//save hashTable library in binary///////////////////////////////////////////////////////////////

	static void nloadLibrary(PARAMETERS *parameters){

		std::ifstream ifs1(estring_replace(par->reference, ".", ".msh").c_str());
		if (!ifs1){
			emessage("Please Build Index", 1);
		}
		std::string line;
		char *ptr;
		std::getline(ifs1, line);
		parameters->mu = std::strtod(line.c_str(), &ptr);
		std::getline(ifs1, line);
		parameters->segma = std::strtod(line.c_str(), &ptr);
		std::getline(ifs1, line);
		unsigned int maxcc = std::strtoul(line.c_str(), &ptr, 10);
		ifs1.close();

		unsigned int cutn = (parameters->mu + parameters->segma * DUPC);
		unsigned int cutn_ = (parameters->mu + parameters->segma * DUPC_);

		parameters->nnhashTable = NULL;

		FILE *flp = fopen(estring_replace(parameters->reference, ".", ".clib").c_str(), "rb");
		if (flp != NULL){
			int version = -1;
			fread((char*)&version, sizeof(version), 1, flp);
			if (version != Lversion){
				emessage("Library Version Error", 6);
			}

			unsigned int tn = 0;
			int step, len, k;

			BSDTS *temp = new BSDTS[maxcc];

			fread((char*)&tn, sizeof(tn), 1, flp);
			parameters->nnhashTable = new BSDTS*[tn];

			unsigned int *eachCt = new unsigned int[tn];
			fread((char*)eachCt, sizeof(unsigned int), tn, flp);

			for (unsigned int i = 0; i < tn; i++){

				if (eachCt[i] > 0){
					fread((char*)temp, sizeof(BSDTS), eachCt[i], flp);
					if (eachCt[i] > cutn_) { parameters->nnhashTable[i] = NULL; continue; }

					step = eachCt[i] / cutn == 0 ? 1 : eachCt[i] / cutn;
					len = eachCt[i] / step;
					parameters->nnhashTable[i] = new BSDTS[len + 1];
					parameters->nnhashTable[i][0] = len;

					for (k = 0; k < eachCt[i]; k++){
						if ((k + 1) % step == 0){
							parameters->nnhashTable[i][k / step + 1] = temp[k];
						}
					}
				}
				else{
					parameters->nnhashTable[i] = NULL;
				}

			}

			delete[]temp;
			delete[] eachCt;

			short seed;
			fread((char*)&(seed), sizeof(seed), 1, flp);
			if (seed != parameters->seed){
				emessage("SEED NOT EQUAL", 6);
			}

		}
		else{
			emessage("Please Build Index", 1);
		}
		fclose(flp);


	}



	static void ndestroy(PARAMETERS *parameters){
		if (parameters->nnhashTable != NULL){
			unsigned int number = (unsigned int)(std::pow(4, parameters->seed));
			for (unsigned int i = 0; i < number; i++){
				if (parameters->nnhashTable[i] != NULL)
					delete[] parameters->nnhashTable[i];
			}
			delete[] parameters->nnhashTable;
			parameters->nnhashTable = NULL;
		}
		

	}


public:
	static PARAMETERS *par;


	const static int Lversion = 4;


};


