#include <iostream>
#include <cstdlib>
#include <cmath>
#include <math.h>
#include <time.h>
#include <fstream>
#include <algorithm>
#include <string>
#include <vector>
#include <fstream>
#include <cstring>        // for strcpy(), strcat()

static std::vector<std::string> split(const  std::string &s, const std::string &delim){
	std::vector<std::string> elems;
	size_t pos = 0;
	size_t len = s.length();
	size_t delim_len = delim.length();
	if (delim_len == 0) return elems;
	while (pos < len)
	{
		size_t find_pos = s.find(delim, pos);
		if (find_pos == std::string::npos)
		{
			elems.push_back(s.substr(pos, len - pos));
			break;
		}
		elems.push_back(s.substr(pos, find_pos - pos));
		pos = find_pos + delim_len;
	}
	return elems;
}


int main(int args, char** argc){
    if(args < 2){
            std::cout<<"Error : Input sam File\n"; 
            return 1;       
    }
    std::ifstream test(argc[1]);
    std::string line;
    double total = 0;
    double map = 0;
    double mapt = 0;
    double unmap = 0;
    double unmapu = 0;
    int distance = 200;
    while(!test.eof()){
         std::getline(test, line);
         if(line.size() == 0 || line[0] == '@'){continue;}  
         std::vector<std::string> allv = split(line, "\t");
         if(allv[1] == "0" || allv[1] == "16"){
                    mapt ++;
                    
                    long long pos1 = atoll(allv[0].substr(allv[0].find("(") + 1, allv[0].find(")") - allv[0].find("(")).c_str());
                    long long pos2 = atoll(allv[3].c_str());   
                    if(line.find("XT:A:U") != std::string::npos) unmapu++; 
                    
                    if(std::abs(pos1 - pos2) < distance) {
                                     map++;
                                     if(line.find("XT:A:U") != std::string::npos) unmap++; 
                    }
         }
         total ++;         
    }
    std::cout<<"UniqueMap  : "<<unmap /  unmapu<<std::endl;
    std::cout<<"TotalUniqueMap  : "<<unmap /  map<<std::endl;
    std::cout<<"Correct MapRatio   : " << map / total<<std::endl;
    std::cout<<"Total MapRatio : " << mapt / total<<std::endl;
    test.close();
}
