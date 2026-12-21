#include "buildIndex.h"

PARAMETERS* buildIndex::par = NULL;


void buildIndex::stat(){

	std::ofstream ofs(estring_replace(par->inputFile, ".", ".stat").c_str());
	std::ifstream ifss(par->inputFile.c_str());

	if (!ifss){
		emessage("Can't Find Reference", 1);
	}

	if (!ofs){
		emessage("Can't Write File", 1);
	}


	BSDTS A = 0, T = 0, C = 0, G = 0, N = 0, U = 0, a = 0, t = 0, c = 0, g = 0, n = 0, u = 0;
	BSDTS TOTAL = 0, total = 0;

	std::string line;
	while (!ifss.eof()){
		std::getline(ifss, line);
		if (line.size() == 0) continue;
		if (line[0] == '>'){
			if (total != 0){
				ofs << total << "\t" << a << "\t" << t << "\t" << c << "\t" << g << "\t" << n << "\t" << u << std::endl;
				a = 0;
				t = 0;
				c = 0;
				g = 0;
				n = 0;
				u = 0;
				total = 0;
			}
			ofs << line.substr(1) << "\t";
		}
		else{
			for (int i = 0; i < line.size(); i++){
				switch (line[i]){
				case 'A':
				case 'a':
					a++;
					A++;
					break;
				case 'T':
				case 't':
					t++;
					T++;
					break;
				case 'C':
				case 'c':
					c++;
					C++;
					break;
				case 'G':
				case 'g':
					g++;
					G++;
					break;
				case 'N':
				case 'n':
					n++;
					N++;
					break;
				case 'U':
				case 'u':
					u++;
					U++;
					break;
				}
			}
			total += line.size();
			TOTAL += line.size();
		}
	}

	if (total != 0){
		ofs << total << "\t" << a << "\t" << t << "\t" << c << "\t" << g << "\t" << n << "\t" << u << std::endl;
	}

	ofs << "TOTAL\t" << TOTAL << "\t" << A << "\t" << T << "\t" << C << "\t" << G << "\t" << N << "\t" << u << std::endl;


	ofs.close();


	initSeed(par, TOTAL);


	ngenerate(&par->nnnhashTable, par->seed);

	ifss.clear();
	ifss.seekg(std::ios::beg);
	if (!ifss){
		emessage("Can't Find Reference", 1);
	}
	std::string chrom = "", nextCh = "";

	std::string str;
	BSDTS index = 0;

	while (!ifss.eof()){
		str = "";
		if (nextCh != chrom){
			chrom = nextCh;
		}

		while (true){
			if (ifss.eof()) break;
			std::getline(ifss, line);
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
		if (str.size() < par->mlen){
			emessage("genomics < seed and mlen", 3);
		}

		std::transform(str.begin(), str.end(), str.begin(), toupper);

		nstat(&par->nnnhashTable, str);

		index += str.size();

	}

	ninit(&par->nnnhashTable, par->seed);


	ifss.clear();
	ifss.seekg(std::ios::beg);
	if (!ifss){
		emessage("Can't Find Reference", 1);
	}
	chrom = "", nextCh = "";
	str = "";
	index = 0;

	while (!ifss.eof()){
		str = "";
		if (nextCh != chrom){
			chrom = nextCh;
		}

		while (true){
			if (ifss.eof()) break;
			std::getline(ifss, line);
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
		if (str.size() < par->mlen){
			emessage("genomics < seed and mlen", 3);
		}

		std::transform(str.begin(), str.end(), str.begin(), toupper);

		ncluster(&par->nnnhashTable, index, str);

		index += str.size();

	}


	ifss.close();



	nsaveLibrary(&par->nnnhashTable, par->seed);


}
