#include <string>
#include <iostream>
#include <fstream>
#include <map>
#include <ctime>
#include <cstdlib>
#include <vector>

unsigned int random(double start, double end)
{
	return (unsigned int)(start + (end - start)*rand() / (RAND_MAX + 1.0));
}

int binarySearch(std::vector<unsigned int> &ch, unsigned int goal){

	goal = goal > 0 ? goal : 0;

	int low = 0;
	int high = ch.size() - 2;

	while (low <= high)
	{
		int middle = (high - low) / 2 + low; // 直接使用(high + low) / 2 可能导致溢出
		if (goal < ch[middle + 1] && goal >= ch[middle])
			return middle;
		//在左半边
		else if (ch[middle] > goal)
			high = middle - 1;
		//在右半边
		else
			low = middle + 1;
	}
	//没找到
	return -1;

}

void generateTemplate(const std::string &sstr, std::ofstream &of, int STRS, int DWS, int UPS, float ERROR_Rate, std::vector<unsigned int>& apos){

     	srand((unsigned)time(NULL));

	std::string tstr, ttstr, tttstr, ttttstr;
	int i;

	unsigned int kp = 0;


	for (int st = 0; st < STRS; st++){


		unsigned int pos = random(0, sstr.size() - UPS);
		std::string str = sstr.substr(pos, random(DWS, UPS));
		
		if(str.find('n') != std::string::npos || str.find('N') != std::string::npos) continue;

		unsigned int ppos = apos[binarySearch(apos, pos)];

		tstr = str;
		int en = random(str.size() * ERROR_Rate / 2, str.size() * ERROR_Rate + 1);
		for (int k = 0; k < en; k++){
			i = random(0, tstr.size());
			{
				char tt;
				switch (random(0, 4)){
				case 0:
					tt = 'A';
					break;
				case 1:
					tt = 'T';
					break;
				case 2:
					tt = 'C';
					break;
				case 3:
					tt = 'G';
					break;
				default:
					break;
				}
				tstr[i] = tt;
			}
		}
		of << ">" << kp++ << "(" << pos - ppos << ")" << std::endl;
		of << tstr << std::endl;


		tstr = str;
		en = random(str.size() * ERROR_Rate / 2, str.size() * ERROR_Rate + 1);
		for (int k = 0; k < en; k++){
			i = random(0, tstr.size());
			{
				char tt;
				switch (random(0, 4)){
				case 0:
					tt = 'A';
					break;
				case 1:
					tt = 'T';
					break;
				case 2:
					tt = 'C';
					break;
				case 3:
					tt = 'G';
					break;
				default:
					break;
				}
				tstr.insert(tstr.begin() + i, tt);
			}
		}
		of << ">" << kp++ << "(" << pos - ppos << ")" << std::endl;
		of << tstr << std::endl;



		tstr = str;
		en = random(str.size() * ERROR_Rate / 2, str.size() * ERROR_Rate + 1);
		for (int k = 0; k < en; k++){
			i = random(0, tstr.size());
			tstr.erase(tstr.begin() + i);
		}
		of << ">" << kp++ << "(" << pos - ppos << ")" << std::endl;
		of << tstr << std::endl;



		tstr = str;
		en = random(str.size() * ERROR_Rate / 2, str.size() * ERROR_Rate + 1);
		for (int k = 0; k < en; k++){
			switch (random(0, 5)){
			case 0:
			case 1:
				i = random(0, tstr.size());
				tstr.erase(tstr.begin() + i);
				break;
			case 2:
			case 3:
				i = random(0, tstr.size());
				{
					char tt;
					switch (random(0, 4)){
					case 0:
						tt = 'A';
						break;
					case 1:
						tt = 'T';
						break;
					case 2:
						tt = 'C';
						break;
					case 3:
						tt = 'G';
						break;
					default:
						break;
					}
					tstr.insert(tstr.begin() + i, tt);
				}
				break;
			case 4:
				i = random(0, tstr.size());
				{
					char tt;
					switch (random(0, 4)){
					case 0:
						tt = 'A';
						break;
					case 1:
						tt = 'T';
						break;
					case 2:
						tt = 'C';
						break;
					case 3:
						tt = 'G';
						break;
					default:
						break;
					}
					tstr[i] = tt;
					break;
			default:
				break;
				}
			}
		}
		of << ">" << kp++ << "(" << pos - ppos << ")" << std::endl;
		of << tstr << std::endl;


	}

}



std::string randStr(int len1, int len2){
	int len = random(len1, len2);
	std::string tstr(len, 'A');
	for (int j = 0; j < len; j++){
		switch (random(0, 4)){
		case 0:
			tstr[j] = 'A';
			break;
		case 1:
			tstr[j] = 'T';
			break;
		case 2:
			tstr[j] = 'C';
			break;
		case 3:
			tstr[j] = 'G';
			break;
		}
	}
	return tstr;

}

int main(int args, char**argc){


	if (args < 6){
		std::cout << "Usage : generate.exe reference readNum readLenDown readLenUp errorRate" << std::endl;
		return 1;
	}

	std::string file = argc[1];
	int readNum = atoi(argc[2]);
	int readLenDown = atoi(argc[3]);
	int readLenUp = atoi(argc[4]);
	float error_num = atof(argc[5]);


	std::ofstream rf("testRandom.fa");
	for (int i = 0; i < readNum * 2; i++){
		rf << ">" << i << std::endl;
		rf << randStr(readLenDown, readLenUp) << std::endl;
	}
	rf.close();

	std::ifstream ef(file.c_str());
	std::ofstream etf("testError.fa");


	std::string ref = "";
	std::string line = "";
	std::vector<unsigned int> chrpos;
	unsigned int index = 0;
	while (!ef.eof()){
		line = "";
		std::getline(ef, line);
		if (line.size() != 0 && line[0] != '>'){
			ref += line;
			index += line.size();
		}
		if (line.size() != 0 && line[0] == '>'){
			chrpos.push_back(index);
		}
	}
	chrpos.push_back(index);


	generateTemplate(ref, etf, readNum, readLenDown, readLenUp, error_num, chrpos);



	etf.close();
	ef.close();

	system("pause");
	return 0;
}
