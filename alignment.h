#pragma once

#include "defh.h"

#include <cmath>
#include <string>
#include <vector>
#include <cstdlib>
#include <map>
#include <utility>
#include <sstream>
#include <assert.h>
#include <algorithm>
#include <stdlib.h>
#include <stdio.h>
#include <limits.h>
#include <string.h>
#include <queue>


#include "referenceLB.h"
#include "eddp.h"
#include "edlib.h"

#include "kxsort.h"



typedef struct dpstruct{


	int **d;
	int **dd;
	int16_t** scoreTable;

	EdlibAlignResult result1;
	EdlibAlignResult result2;

	const static int step = 8;

	dpstruct(){
		d = new int *[ARRAYS];
		dd = new int *[ARRAYS];
		scoreTable = new int16_t*[ARRAYS];
		for (int i = 0; i < ARRAYS; i++){
			d[i] = new int[ARRAYS];
			dd[i] = new int[ARRAYS];
			scoreTable[i] = new int16_t[ARRAYS + 1 + 32]();
			memset(dd[i], 0, ARRAYS * sizeof(int));
		}
		result1.alignData = new AlignmentData(BLOCKSZ, ARRAYS);
		result1.config.k = -1;
		result1.config.mode = EDLIB_MODE_HW;
		result1.config.task = EDLIB_TASK_PATH;
		result2.alignData = new AlignmentData(BLOCKSZ, ARRAYS);
		result2.config.k = -1;
		result2.config.mode = EDLIB_MODE_SHW;
		result2.config.task = EDLIB_TASK_PATH;
	}
	~dpstruct(){
		for (int i = 0; i < ARRAYS; i++){
			delete[] d[i];
			delete[] dd[i];
			delete[] scoreTable[i];
		}
		delete[] dd;
		delete[] d;
		delete[] scoreTable;
		edlibFreeAlignResult(result1);
		edlibFreeAlignResult(result2);
	}

}DPST;

typedef struct serror{
	int sum;
	int summ;
	int sumd;
	int sumi;
	int qb;
	int tb;
	int qe;
	int te;

	std::vector< std::pair<short, short> > pos;
	std::vector< char > chr;
	std::vector< short > tapos;
	std::vector< std::pair<short, short> > tpos;
	std::vector< char > chrt;
	std::vector< short > tapost;
	std::vector< std::pair<short, short> > tposn;
	std::vector< char > chrtn;
	std::vector< short > tapostn;
	std::string sourceb;
	std::string targetb;
	std::string t4;

	serror(){
		init();
	}
	void init(){
		sum = 0;
		summ = 0;
		sumd = 0;
		sumi = 0;
		qb = -1;
		tb = -1;
		qe = -1;
		te = -1;
	}
}SERROR;

typedef struct labv{
	int num;
	int dlen;
	int minscore;
	int score;
	labv(){
		num = -1;
		dlen = 0;
		minscore = 10000;
		score = 10000;
	}
} LABV;

typedef struct{

	std::vector<LABV> numcn;
	SAMH sh;
	SERROR ser;
	DPST dpst;
	std::vector<bp_match> amatch;
	std::vector<  std::pair<BSDTS, int> > list1, list2, listtemp;
	std::vector<int> reduplecation1, reduplecation2;
	std::vector<int> validlen1, validlen2;
	std::vector< std::pair< short, short > > mpt;
	std::vector< std::pair< short, std::string > > mpst;
	std::vector< std::pair< short, short > > mp;
	std::vector< std::pair< short, std::string > > mps;
	std::vector<  std::pair<BSDTS, int> >  tvv;
	std::vector< std::pair<BSDTS, int> >  vtt;
	std::vector<bp_match> rtt;
	std::vector<  std::pair<BSDTS, int> > vee;

}alndt;


namespace DirectGenomics{
#define maxm(a,b)    (((a) > (b)) ? (a) : (b))
#define minm(a,b)    (((a) < (b)) ? (a) : (b))
#define ABS(x,y) (x>y?x-y:y-x)

	//////////////////////////////////////////////////////
	static int LCS(const std::string &query, const std::string &text, int& bi, int& bj, int& ei, int& ej)
	{

		int i, j;
		int posi, posj, len;
		int len_query = query.size(), len_text = text.size();

		//数组c记录匹配情况,模拟二维矩阵
		int *c = new int[len_text];
		posi = -1, posj = -1;
		len = 0;

		for (i = 0; i < len_query; i++)
		{
			//不反过来会把之前数组元素冲掉的，因为后面的元素需要根据前面的元素计算
			for (j = len_text - 1; j >= 0; j--)
			{
				if (query[i] == text[j])
				{
					if (i == 0 || j == 0)
						c[j] = 1;
					else
						c[j] = c[j - 1] + 1;
				}
				else
					c[j] = 0;

				if (c[j] > len){
					len = c[j];
					posi = i;
					posj = j;
				}
			}
		}
		//printf("%d %d\n", posi - len + 1, posj - len + 1);

		bi = posi - len + 1;
		bj = posj - len + 1;
		ei = posi;
		ej = posj;


#ifdef DEBUG
		for (i = 0; i < len; i++){
			if (query[i + posi] != text[i + posj]){
				emessage("LCS NOT EQUAL", 2);
			}
		}
#endif

		delete[]c;
		return len;
	}


	//sse or gpu //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
	static int eDis2(const std::string& source, const std::string& target, std::vector< std::pair<short, short> > &pos, std::vector< char > &chr, std::vector< short > &tapos, int &bi, int &bj, int &ei, int &ej, DPST *dpst){

		int i, j;

		int ma = MA2, mism = MISM2, gp = GP2, gpext = GPEXT2;///////////////////////////////////////////////////////////////////////////////////////4, -3, -2, -1

		int len = source.size() + 1;
		int len2 = target.size() + 1;

		for (i = 0; i < len; i++){
			memset(dpst->dd[i], 0, len2 * sizeof(int));
		}

		for (i = 0; i <= source.length(); i++)
			dpst->d[i][0] = 0;
		for (j = 0; j <= target.length(); j++)
			dpst->d[0][j] = 0;

		int res = 0;
		int ki = 0, kj = 0;
		int edIns, edDel, edRep;

		for (i = 1; i <= source.length(); i++)
		{
			for (j = 1; j <= target.length(); j++)
			{	

				edIns = dpst->d[i][j - 1] + gp + dpst->dd[i][j - 1] * gpext; //gpext * (k - 1) + gp , matrix store k
				edDel = dpst->d[i - 1][j] + gp + dpst->dd[i - 1][j] * gpext; //gpext * (k - 1) + gp , matrix store k
				edRep = dpst->d[i - 1][j - 1] + (source[i - 1] == target[j - 1] ? ma : mism);

				dpst->d[i][j] = maxm(maxm(maxm(edIns, edDel), edRep), 0);

				if (dpst->d[i][j] == edIns){
					dpst->dd[i][j] = dpst->dd[i][j - 1] + 1;
				}
				else if (dpst->d[i][j] == edDel){
					dpst->dd[i][j] = dpst->dd[i - 1][j] + 1;
				}

				if (dpst->d[i][j] > res){
					res = dpst->d[i][j];
					ki = i;
					kj = j;
				}


			}
		}

		//回溯
		i = ki;
		j = kj;
		int sum = 0;
		while (dpst->d[i][j] != 0){
			//std::cout<<i<<"\t"<<j<<std::endl;
			if (i > 0 && j > 0 && dpst->d[i][j] - dpst->d[i - 1][j - 1] == mism){
				pos.push_back(std::make_pair(i, MIST));
				//std::cout<<i<<"\t"<<MIST<<std::endl;
				tapos.push_back(j);
				i -= 1;
				j -= 1;
				chr.push_back(target[j]);

#ifdef DEBUG
				sum += mism;
				if (source[i] == target[j]){
					emessage("ED EQUAL", 2);
				}
#endif

			}
			else if (j > 0 && (dpst->d[i][j] - dpst->d[i][j - 1] == gp + dpst->dd[i][j - 1] * gpext)){

#ifdef DEBUG
				sum += gp + dpst->dd[i][j - 1] * gpext;
#endif

				pos.push_back(std::make_pair(i, DELT));
				//std::cout<<i<<"\t"<<DELT<<std::endl;
				tapos.push_back(j);
				j -= 1;
				chr.push_back(target[j]);
			}
			else if (i > 0 && (dpst->d[i][j] - dpst->d[i - 1][j] == gp + dpst->dd[i - 1][j] * gpext)){

#ifdef DEBUG
				sum += gp + dpst->dd[i - 1][j] * gpext;
#endif

				pos.push_back(std::make_pair(i, INST));
				//std::cout<<i<<"\t"<<INST<<std::endl;
				tapos.push_back(j);
				i -= 1;
				chr.push_back(source[i]);
			}
			else{
				i -= 1;
				j -= 1;

#ifdef DEBUG
				sum += ma;
				if (source[i] != target[j]){
					emessage("ED NOT EQUAL", 2);
				}
#endif

			}

		}

		bi = i;
		bj = j;
		ei = ki;
		ej = kj;

#ifdef DEBUG
		if (sum != res){
			emessage("SUM not equal", 2);
		}
#endif

		return res;
	}


	//sse or gpu////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
	static int eDis1(const std::string& source, const std::string& target, std::vector< std::pair<short, short> > &pos, std::vector< char > &chr, std::vector< short > &tapos, DPST *dpst){

		int i, j;

		int ma = MA1, mism = MISM1, gp = GP1;//////////////////////////////////////////////////////////////////////////////

		int len = source.size() + 1;
		int len2 = target.size() + 1;

		for (i = 0; i <= source.length(); i++)
			dpst->d[i][0] = i * gp;
		for (j = 0; j <= target.length(); j++)
			dpst->d[0][j] = j * gp;

		int edIns, edDel, edRep;

		for (i = 1; i <= source.length(); i++)
		{
			for (j = 1; j <= target.length(); j++)
			{
				if ((source[i - 1] == target[j - 1]))
				{
					dpst->d[i][j] = dpst->d[i - 1][j - 1] + ma; //不需要编辑操作
				}
				else
				{
					edIns = dpst->d[i][j - 1] + gp; //source 插入字符
					edDel = dpst->d[i - 1][j] + gp; //source 删除字符
					edRep = dpst->d[i - 1][j - 1] + mism; //source 替换字符
					dpst->d[i][j] = minm(minm(edIns, edDel), edRep);
				}
			}
		}

		int res = dpst->d[source.length()][target.length()];


		//回溯
		i = source.length();
		j = target.length();
		int sum = 0;
		while (i > 0 || j > 0){
			//std::cout<<i<<"\t"<<j<<std::endl;
			if (i > 0 && j > 0 && dpst->d[i][j] == dpst->d[i - 1][j - 1] + mism){
				pos.push_back(std::make_pair(i, MIST));
				//std::cout<<i<<"\t"<<MIST<<std::endl;
				tapos.push_back(j);
				i -= 1;
				j -= 1;
				chr.push_back(target[j]);

#ifdef DEBUG
				sum += mism;
				if (source[i] == target[j]){
					emessage("ED EQUAL", 2);
				}
#endif

			}
			else if (j > 0 && dpst->d[i][j] == dpst->d[i][j - 1] + gp){
				pos.push_back(std::make_pair(i, DELT));
				//std::cout<<i<<"\t"<<DELT<<std::endl;
				tapos.push_back(j);
				j -= 1;
				chr.push_back(target[j]);

#ifdef DEBUG
				sum += gp;
#endif

			}
			else if (i > 0 && dpst->d[i][j] == dpst->d[i - 1][j] + gp){
				pos.push_back(std::make_pair(i, INST));
				//std::cout<<i<<"\t"<<INST<<std::endl;
				tapos.push_back(j);
				i -= 1;
				chr.push_back(source[i]);

#ifdef DEBUG
				sum += gp;
#endif

			}
			else{
				i -= 1;
				j -= 1;

#ifdef DEBUG
				sum += ma;
				if (source[i] != target[j]){
					emessage("ED NOT EQUAL", 2);
				}
#endif

			}

		}

#ifdef DEBUG
		if (sum != res){
			emessage("SUM not equal", 2);
		}
#endif

		return res;
	}

	static void mergeDis(const std::string &source, std::vector< std::pair<short, short> > &pos, std::vector< char > &chr, std::vector< short > &tapos, std::vector< std::pair< short, short > > &npos, std::vector< std::pair< short, std::string > > &content, SERROR &ser){

		int i;

		content.clear();
		npos.clear();

		if (pos.size() != 0){

			//合并
			int t1 = -1, t2, t3, t5;
	
			for (i = 0; i < pos.size(); i++){
				if (t1 == -1){
					t1 = pos[i].first;
					t2 = pos[i].second;
					t3 = 1;
					ser.t4 = chr[i];
					t5 = pos[i].first - 1;
				}
				else if ((t5 == pos[i].first && t2 == pos[i].second && t2 != DELT) || (t1 == pos[i].first && t2 == pos[i].second)){
					t3 += 1;
					ser.t4 = chr[i] + ser.t4;
					t5--;
				}
				else{
					if (t2 != DELT)
						npos.push_back(std::make_pair(t5 + 1, t2));
					else
						npos.push_back(std::make_pair(t1, t2));
					content.push_back(std::make_pair(t3, ser.t4));
					t1 = pos[i].first;
					t2 = pos[i].second;
					t3 = 1;
					ser.t4 = chr[i];
					t5 = pos[i].first - 1;
				}

#ifdef DEBUG
				if (pos[i].second == MIST && chr[i] == source[pos[i].first - 1]){
					emessage("ED EQUAL", 2);
				}
#endif				

			}
			if (t2 != DELT)
				npos.push_back(std::make_pair(t5 + 1, t2));
			else
				npos.push_back(std::make_pair(t1, t2));
			content.push_back(std::make_pair(t3, ser.t4));


			if (npos.size() != 0){
				if (npos.begin()->first == source.length() && npos.begin()->second == DELT){
					npos.erase(npos.begin());
					content.erase(content.begin());
				}
			}
			if (npos.size() != 0){
				if (npos.rbegin()->first == 0 && npos.rbegin()->second == DELT){
					npos.pop_back();
					content.pop_back();
				}
			}


			for (i = 0; i < npos.size(); i++){
				//std::cout << npos[i].first << "\t" << npos[i].second << "\t" << content[i].first << "\t" << content[i].second << std::endl;
				ser.sum += content[i].first;
				if (npos[i].second == MIST)
					ser.summ += content[i].first;
				else if (npos[i].second == DELT)
					ser.sumd += content[i].first;
				else if (npos[i].second == INST)
					ser.sumi += content[i].first;
			}


			std::reverse(npos.begin(), npos.end());
			std::reverse(content.begin(), content.end());

		}

	}

	static void printAlignment(const char* query, const int queryLength,
		const char* target, const int targetLength,
		const unsigned char* alignment, const int alignmentLength,
		const int position, const EdlibAlignMode modeCode, std::vector< std::pair<short, short> >& pos, std::vector< char >& chr, std::vector< short >& tapos) {

		int tIdx;
		int qIdx;
		int i, j;



		/*
		std::cout << "Source : " << query << std::endl;
		std::cout << "Target : " << target << std::endl;

		tIdx = -1;
		qIdx = -1;
		if (modeCode == EDLIB_MODE_HW) {
			tIdx = position;
			for (i = 0; i < alignmentLength; i++) {
				if (alignment[i] != EDLIB_EDOP_INSERT)
					tIdx--;
			}
		}
	
		for (int start = 0; start < alignmentLength; start += 50) {
		
			// query
			printf("Q: ");
			int startQIdx = qIdx;
			for (j = start; j < start + 50 && j < alignmentLength; j++) {
				if (alignment[j] == EDLIB_EDOP_DELETE)
					printf("-");
				else
					printf("%c", query[++qIdx]);
				if (j == start)
					startQIdx = qIdx;
			}
			printf(" (%d - %d)\n", startQIdx > 0 ? startQIdx : 0, qIdx);

			// match / mismatch
			printf("   ");
			for (j = start; j < start + 50 && j < alignmentLength; j++) {
				printf(alignment[j] == EDLIB_EDOP_MATCH ? "|" : " ");
			}
			printf("\n");

			// target
			printf("T: ");
			int startTIdx;
			for (j = start; j < start + 50 && j < alignmentLength; j++) {
				if (alignment[j] == EDLIB_EDOP_INSERT)
					printf("-");
				else
					printf("%c", target[++tIdx]);
				if (j == start)
					startTIdx = tIdx;
			}
			printf(" (%d - %d)\n", startTIdx > 0 ? startTIdx : 0, tIdx);

		}
		//*/		

		tIdx = -1;
	    qIdx = -1;
		if (modeCode == EDLIB_MODE_HW) {
			tIdx = position;
			for (i = 0; i < alignmentLength; i++) {
				if (alignment[i] != EDLIB_EDOP_INSERT)
					tIdx--;
			}
		}


		if (tIdx > 0){
			for (i = 0; i <= tIdx; i++){
				pos.push_back(std::make_pair(qIdx + 1, DELT));
				chr.push_back(target[i]);
				tapos.push_back(i + 1);
				//std::cout << qIdx + 1 << "-" << i + 1 << "\t" << DELT << std::endl;
			}
		}
		
		for (j = 0; j < alignmentLength; j++) {

			if (alignment[j] == EDLIB_EDOP_MISMATCH){
				++qIdx;
				++tIdx;
				pos.push_back(std::make_pair(qIdx+1, MIST));
				chr.push_back(target[tIdx]);
				tapos.push_back(tIdx+1);
				//std::cout << qIdx << "-" << tIdx << "\t" << MIST  << std::endl;
			}
			else if (alignment[j] == EDLIB_EDOP_INSERT){
				++qIdx;
				pos.push_back(std::make_pair(qIdx+1, INST));
				chr.push_back(query[qIdx]);
				tapos.push_back(tIdx+1);
				//std::cout << qIdx << "-" << tIdx << "\t" << INST << std::endl;
			}
			else if (alignment[j] == EDLIB_EDOP_DELETE){
				++tIdx;
				pos.push_back(std::make_pair(qIdx+1, DELT));
				chr.push_back(target[tIdx]);
				tapos.push_back(tIdx+1);
				//std::cout << qIdx << "-" << tIdx << "\t" << DELT << std::endl;
			}
			else{
				++qIdx;
				++tIdx;
			}

		}

		if (tIdx < targetLength){
			for (i = tIdx + 1; i < targetLength; i++){
				pos.push_back(std::make_pair(qIdx + 1, DELT));
				chr.push_back(target[i]);
				tapos.push_back(i + 1);
				//std::cout << qIdx + 1 << "-" << i + 1 << "\t" << DELT << std::endl;
			}
		}


	
#ifdef DEBUG	
		if (queryLength != qIdx + 1){
			emessage("QueryLength Not Equal", 5);
		}
#endif


	}

	static void EditDistance(const std::string& source, const std::string& target, std::vector< std::pair< short, short > > &npos, std::vector< std::pair< short, std::string > > &content, DPST *dpst, SERROR &ser)
	{
		int i;


		ser.pos.clear();
		ser.chr.clear();
		ser.tapos.clear();
		ser.tpos.clear();
		ser.chrt.clear();
		ser.tapost.clear();
		ser.tposn.clear();
		ser.chrtn.clear();
		ser.tapostn.clear();
		ser.sourceb.clear();
		ser.targetb.clear();



#if MY == 1

		int bi = ser.qb, bj = ser.tb, ei = ser.qe, ej = ser.te;
		bool fg = true;

		{
			ser.tpos.clear();
			ser.chrt.clear();
			ser.tapost.clear();

			ser.sourceb = source.substr(ei);
			ser.targetb = target.substr(ej);

			
			dpst->result2.editDistance = -1;
			dpst->result2.numLocations = 0;
			dpst->result2.alignmentLength = 0;
			dpst->result2.alphabetLength = 0;
			
			fg = ser.sourceb.size() <= ser.targetb.size();

			if (ser.sourceb.size() != 0 && ser.targetb.size() != 0 && fg){
				edlibAlign(ser.sourceb.c_str(), ser.sourceb.size(), ser.targetb.c_str(), ser.targetb.size(), dpst->result2.config, dpst->result2);

				if (dpst->result2.alignment){
					printAlignment(ser.sourceb.c_str(), ser.sourceb.size(), ser.targetb.c_str(), ser.targetb.size(),
						dpst->result2.alignment, dpst->result2.alignmentLength,
						*(dpst->result2.endLocations), dpst->result2.config.mode, ser.tpos, ser.chrt, ser.tapost);
				}

				for (i = ser.tpos.size() - 1; i >= 0; i--){
					ser.pos.push_back(std::make_pair(ser.tpos[i].first + ei, ser.tpos[i].second));
					ser.chr.push_back(ser.chrt[i]);
					ser.tapos.push_back(ser.tapost[i] + ej);
				}
			}
			else{
				eDis1(ser.sourceb, ser.targetb, ser.tpos, ser.chrt, ser.tapost, dpst);
				for (i = 0; i < ser.tpos.size(); i++){
					ser.pos.push_back(std::make_pair(ser.tpos[i].first + ei, ser.tpos[i].second));
					ser.chr.push_back(ser.chrt[i]);
					ser.tapos.push_back(ser.tapost[i] + ej);
				}
			}	

		}


		{
			ser.tpos.clear();
			ser.chrt.clear();
			ser.tapost.clear();

			ser.sourceb = source.substr(0, bi);
			ser.targetb = target.substr(0, bj);

			std::reverse(ser.sourceb.begin(), ser.sourceb.end());
			std::reverse(ser.targetb.begin(), ser.targetb.end());


			dpst->result2.editDistance = -1;
			dpst->result2.numLocations = 0;
			dpst->result2.alignmentLength = 0;
			dpst->result2.alphabetLength = 0;
			
			fg = ser.sourceb.size() <= ser.targetb.size();

			if (ser.sourceb.size() != 0 && ser.targetb.size() != 0 && fg){
				edlibAlign(ser.sourceb.c_str(), ser.sourceb.size(), ser.targetb.c_str(), ser.targetb.size(), dpst->result2.config, dpst->result2);

				if (dpst->result2.alignment){
					printAlignment(ser.sourceb.c_str(), ser.sourceb.size(), ser.targetb.c_str(), ser.targetb.size(),
						dpst->result2.alignment, dpst->result2.alignmentLength,
						*(dpst->result2.endLocations), dpst->result2.config.mode, ser.tpos, ser.chrt, ser.tapost);
				}

				for (i = 0; i < ser.tpos.size(); i++){
					if (ser.tpos[i].second == DELT){
						ser.pos.push_back(std::make_pair(bi - ser.tpos[i].first, ser.tpos[i].second));
					}
					else{
						ser.pos.push_back(std::make_pair(bi - ser.tpos[i].first + 1, ser.tpos[i].second));
					}
					ser.chr.push_back(ser.chrt[i]);
					if (ser.tpos[i].second == INST){
						ser.tapos.push_back(bj - ser.tapost[i]);
					}
					else{
						ser.tapos.push_back(bj - ser.tapost[i] + 1);
					}
				}
			}
			else{
				eDis1(ser.sourceb, ser.targetb, ser.tpos, ser.chrt, ser.tapost, dpst);
				for (i = ser.tpos.size() - 1; i >= 0; i--){
					if (ser.tpos[i].second == DELT){
						ser.pos.push_back(std::make_pair(bi - ser.tpos[i].first, ser.tpos[i].second));
					}
					else{
						ser.pos.push_back(std::make_pair(bi - ser.tpos[i].first + 1, ser.tpos[i].second));
					}
					ser.chr.push_back(ser.chrt[i]);
					if (ser.tpos[i].second == INST){
						ser.tapos.push_back(bj - ser.tapost[i]);
					}
					else{
						ser.tapos.push_back(bj - ser.tapost[i] + 1);
					}
				}
			}
			
			
		}


#else



		int bi = 0, bj = 0, ei = 0, ej = 0;

		
		{
			int res = eDis2(source, target, ser.tposn, ser.chrtn, ser.tapostn, bi, bj, ei, ej, dpst);

		}



		{
			ser.tpos.clear();
			ser.chrt.clear();
			ser.tapost.clear();

			ser.sourceb = source.substr(ei);
			ser.targetb = target.substr(ej);

			eDis1(ser.sourceb, ser.targetb, ser.tpos, ser.chrt, ser.tapost, dpst);


			for (i = 0; i < ser.tpos.size(); i++){
				ser.pos.push_back(std::make_pair(ser.tpos[i].first + ei, ser.tpos[i].second));
				ser.chr.push_back(ser.chrt[i]);
				ser.tapos.push_back(ser.tapost[i] + ej);
			}

		}


		ser.pos.insert(ser.pos.end(), ser.tposn.begin(), ser.tposn.end());
		ser.chr.insert(ser.chr.end(), ser.chrtn.begin(), ser.chrtn.end());
		ser.tapos.insert(ser.tapos.end(), ser.tapostn.begin(), ser.tapostn.end());


		{
			ser.tpos.clear();
			ser.chrt.clear();
			ser.tapost.clear();

			ser.sourceb = source.substr(0, bi);
			ser.targetb = target.substr(0, bj);

			std::reverse(ser.sourceb.begin(), ser.sourceb.end());
			std::reverse(ser.targetb.begin(), ser.targetb.end());


			eDis1(ser.sourceb, ser.targetb, ser.tpos, ser.chrt, ser.tapost, dpst);

			for (i = ser.tpos.size() - 1; i >= 0; i--){
				if (ser.tpos[i].second == DELT){
					ser.pos.push_back(std::make_pair(bi - ser.tpos[i].first, ser.tpos[i].second));
				}
				else{
					ser.pos.push_back(std::make_pair(bi - ser.tpos[i].first + 1, ser.tpos[i].second));
				}
				ser.chr.push_back(ser.chrt[i]);
				if (ser.tpos[i].second == INST){
					ser.tapos.push_back(bj - ser.tapost[i]);
				}
				else{
					ser.tapos.push_back(bj - ser.tapost[i] + 1);
				}
			}

		}

#endif



#ifdef DEBUG
		if (ser.pos.size() != 0){
			for (i = 0; i < ser.pos.size() - 1; i++){
				int k1 = ser.pos[i].first, k2 = ser.tapos[i];
				if (ser.pos[i].second == MIST || ser.pos[i].second == INST)
					k1 = ser.pos[i].first - 1;
				if (ser.pos[i].second == MIST || ser.pos[i].second == DELT)
					k2 = ser.tapos[i] - 1;
				if (k1 - ser.pos[i + 1].first != k2 - ser.tapos[i + 1]){
					emessage("EDS NOT EQUAL", 2);
				}
				while (k1 > ser.pos[i + 1].first && k2 > ser.tapos[i + 1]){
					if (source[k1 - 1] != target[k2 - 1]){
						emessage("ED NOT EQUAL", 2);
					}
					k1--;
					k2--;
				}
			}
		}
#endif

		mergeDis(source, ser.pos, ser.chr, ser.tapos, npos, content, ser);


	}

	//delete rate, insert rate,  mismatch rate threshold split compare/////////////////////////////////////////
	static int FLS(const std::string& source, std::vector< std::pair< short, short > > &npos, std::vector< std::pair< short, std::string > > &content, const PARAMETERS *par, SERROR &ser, bool &flag){
		int i;
		int len = source.length();
		if (ser.sum < len * (par->mismatchRate + par->inDelRate + par->inDelRate)
			&& ser.summ < len * par->mismatchRate * ETHV && ser.sumd < len * par->inDelRate * GAPV && ser.sumi < len * par->inDelRate * GAPV){
			flag = true;
			return len;
		}

		int sum = ser.sum, summ = ser.summ, sumd = ser.sumd, sumi = ser.sumi;
		int clen = 0;
		int index1 = 0;
		int index2 = npos.size() - 1;
		int pos1 = 0, pos2 = 0;
		float rate1 = 1, rate2 = 1, rate1m = 1, rate1i = 1, rate1d = 1, rate2m = 1, rate2i = 1, rate2d = 1;
		int id1 = index1;
		int id2 = index2;
		bool do1 = false, do2 = false;
		
		if (content.size() > 0){
			while (true){

				int temp1 = sum - content[index1].first;

				int temp1m = summ, temp1d = sumd, temp1i = sumi;
				if (npos[index1].second == DELT){
					temp1d -= content[index1].first;
				}
				else if (npos[index1].second == INST){
					temp1i -= content[index1].first;
				}
				else{
					temp1m -= content[index1].first;
				}

				int post1 = -1;
				if (npos[index1].second == DELT){
					post1 = npos[index1].first;
				}
				else{
					post1 = npos[index1].first + content[index1].first - 1;
				}
				clen = len - post1 - pos2;
				rate1 = temp1 * 1.0f / clen;

				rate1m = temp1m * 1.0f / clen;
				rate1i = temp1i * 1.0f / clen;
				rate1d = temp1d * 1.0f / clen;


				int temp2 = sum - content[index2].first;

				int temp2m = summ, temp2d = sumd, temp2i = sumi;
				if (npos[index2].second == DELT){
					temp2d -= content[index2].first;
				}
				else if (npos[index2].second == INST){
					temp2i -= content[index2].first;
				}
				else{
					temp2m -= content[index2].first;
				}

				int post2 = -1;
				if (npos[index2].second == DELT){
					post2 = len - npos[index2].first;
				}
				else{
					post2 = len - npos[index2].first + 1;
				}
				clen = len - pos1 - post2;
				rate2 = temp2 * 1.0f / clen;

				rate2m = temp2m * 1.0f / clen;
				rate2i = temp2i * 1.0f / clen;
				rate2d = temp2d * 1.0f / clen;


				if (rate1 < rate2){
					sum = temp1;
					summ = temp1m;
					sumi = temp1i;
					sumd = temp1d;
					pos1 = post1;
					id1 = index1;
					do1 = true;
					clen = len - pos1 - pos2;
					if (rate1 < (par->mismatchRate + par->inDelRate + par->inDelRate) && rate1m < par->mismatchRate * ETHV && rate1d < par->inDelRate * GAPV && rate1i < par->inDelRate * GAPV){
						break;
					}
				}
				else{
					sum = temp2;
					summ = temp2m;
					sumi = temp2i;
					sumd = temp2d;
					pos2 = post2;
					id2 = index2;
					do2 = true;
					clen = len - pos1 - pos2;
					if (rate2 < (par->mismatchRate + par->inDelRate + par->inDelRate) && rate2m < par->mismatchRate * ETHV && rate2d < par->inDelRate * GAPV && rate2i < par->inDelRate * GAPV){
						break;
					}
				}

				if (index1 == index2){ break; }

				if (rate1 < rate2){
					index1++;
				}
				else{
					index2--;
				}

			}
		}


		if (clen < par->mlen){
			flag = false;
			return 0;
		}

		flag = true;
		int clent = source.length();

		index1 = id1;
		index2 = id2;
		

		ser.sum = sum;
		ser.summ = summ;
		ser.sumd = sumd;
		ser.sumi = sumi;

		int l = npos.size() - 1;

		if (do1){
			for (i = 0; i < index1; i++){
				npos.erase(npos.begin());
				content.erase(content.begin());
			}
			int pos = -1;
			if (npos.begin()->second == DELT){
				pos = npos.begin()->first;
			}
			else{
				pos = npos.begin()->first + content.begin()->first - 1;
			}
			npos.begin()->first = 1;
			npos.begin()->second = INST;
			content.begin()->first = pos;
			content.begin()->second = source.substr(0, pos);
			clent -= content.begin()->first;
			ser.sum += pos;
			ser.sumi += pos;
		}


		if (do2){
			for (i = 0; i < l - index2; i++){
				npos.pop_back();
				content.pop_back();
			}
			int pos = -1;
			if (npos.rbegin()->second == DELT){
				pos = npos.rbegin()->first + 1;
			}
			else{
				pos = npos.rbegin()->first;
			}
			npos.rbegin()->first = pos;
			npos.rbegin()->second = INST;
			content.rbegin()->first = len - pos + 1;
			content.rbegin()->second = source.substr(pos - 1);
			clent -= (content.rbegin()->first);
			ser.sum += (len - pos + 1);
			ser.sumi += (len - pos + 1);
		}


#ifdef DEBUG
		if (clen != clent){
			emessage("CLIP LENGTH ERROR", 2);
		}
		if (ser.sum != (ser.summ + ser.sumi + ser.sumd)){
			emessage("SUM LENGTH ERROR", 2);
		}
#endif	

		return clen;

	}

	static void trim(std::vector< std::pair< short, short > > &mp, std::vector< std::pair< short, std::string > > &mps, const std::string &ttstr, int &clen1, int &clen2, int &sum){

		while (true){
			bool out = true;
			if (mp.size() != 0){
				if (mp.begin()->first == 1 + clen1 && (mp.begin()->second == INST || mp.begin()->second == MIST)){
					clen1 += mps.begin()->first;
					sum -= mps.begin()->first;
					mp.erase(mp.begin());
					mps.erase(mps.begin());
					out = false;
				}
			}
			if (mp.size() != 0){
				if (mp.rbegin()->first + mps.rbegin()->first - 1 == ttstr.length() - clen2 && (mp.rbegin()->second == INST || mp.rbegin()->second == MIST)){
					clen2 += mps.rbegin()->first;
					sum -= mps.rbegin()->first;
					mp.pop_back();
					mps.pop_back();
					out = false;
				}
			}
			if (mp.size() != 0){
				if (mp.begin()->first == 0 + clen1 && mp.begin()->second == DELT){
					sum -= mps.begin()->first;
					mp.erase(mp.begin());
					mps.erase(mps.begin());
					out = false;
				}
			}
			if (mp.size() != 0){
				if (mp.rbegin()->first == ttstr.length() - clen2 && mp.rbegin()->second == DELT){
					sum -= mps.rbegin()->first;
					mp.pop_back();
					mps.pop_back();
					out = false;
				}
			}
			if (out){
				break;
			}
		}

	}

	static int binarySearch(const std::vector<BSDTS> &ch, BSDTS goal){

		int low, high;

		goal = goal > 0 ? goal : 0;

		low = 0;
		high = ch.size() - 2;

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


	typedef std::pair<BSDTS, int> P64;

	struct RadixTraitsP64 {
		static const int nBytes = 16;
		static int kth_byte(const P64 &x, int k) {
			if (k >= 8) return x.first >> ((k - 8) * 8) & 0xFF;
			return x.second >> (k * 8) & 0xFF;
		}
		static bool compare(const P64 &x, const P64 &y) {
			return x < y;
		}
	};


	struct lessthan {
		inline bool operator()(const std::pair<BSDTS, int> &x, const std::pair<BSDTS, int> &y) const {
			return x.first < y.first;
		}
	};
	struct rightshift {
		inline int operator()(const std::pair<BSDTS, int> &x, const unsigned offset) {
			return x.first >> offset;
		}
	};
	static void sortMatch(std::vector< std::pair<BSDTS, int> > &ve){
		if (ve.size() > 1)
			//std::sort(ve.begin(), ve.end(), compareMatch);
			//boost::sort::spreadsort::integer_sort(ve.begin(), ve.end(), rightshift(), lessthan());
			kx::radix_sort(ve.begin(), ve.end(), RadixTraitsP64());
	}


	static void removeAdjacentMatch(std::vector< std::pair<BSDTS, int> > &ve, std::vector<int> &vr, short s, int& maxRe,
		std::vector<  std::pair<BSDTS, int> >  &t, std::vector< std::pair<BSDTS, int> >  &vtt){

		if (ve.size() >= 1){

			int i;
			int count;
			std::pair<BSDTS, int>* tt = &ve[0];


			t.clear();


			count = 1;
			vtt.clear();
			vtt.push_back(*tt);

			for (i = 1; i < ve.size(); i++){
				if (ve[i].first - tt->first < s){
					count++;
					vtt.push_back(ve[i]);
					continue;
				}
				if (count > maxRe) maxRe = count;
				vr.push_back(count);

				t.push_back(vtt[count / 2]);

				tt = &ve[i];
				count = 1;
				vtt.clear();
				vtt.push_back(*tt);

			}
			if (count > maxRe) maxRe = count;
			vr.push_back(count);

			t.push_back(vtt[count / 2]);

			ve.swap(t);
		}
	}


	static void removeAdjacentMatch(std::vector< std::pair<BSDTS, int> > &ve, std::vector<int> &vr, std::vector< int > &validlen, short s, int seed, int& maxRe, int &maxVl, 
		std::vector<  std::pair<BSDTS, int> >  &t, std::vector< std::pair<BSDTS, int> >  &vtt){

		if (ve.size() >= 1){

			BSDTS prepos;
			int i;
			int count;
			int vlen;
			std::pair<BSDTS, int>* tt = &ve[0];


			t.clear();
			

			count = 1;
			vtt.clear();
			vtt.push_back(*tt);

			vlen = seed;
			prepos = tt->first;		

			for (i = 1; i < ve.size(); i++){
				if (ve[i].first - tt->first < s){

					if (ve[i].first != tt->first){
						count++;
						vtt.push_back(ve[i]);

						vlen += ve[i].first - prepos > seed ? seed : ve[i].first - prepos;
						prepos = ve[i].first;
					}

					continue;
				}	
				
				if (vlen > maxVl) maxVl = vlen;
				validlen.push_back(vlen);
				if (count > maxRe) maxRe = count;
				vr.push_back(count);

				t.push_back(vtt[count / 2]);

				tt = &ve[i];
				count = 1;
				vtt.clear();
				vtt.push_back(*tt);

				vlen = seed;
				prepos = tt->first;

			}
			if (vlen > maxVl) maxVl = vlen;
			validlen.push_back(vlen);
			if (count > maxRe) maxRe = count;
			vr.push_back(count);

			t.push_back(vtt[count / 2]);

			ve.swap(t);
		}
	}


	static void removeInDup(std::vector< std::pair<BSDTS, int> > &ve, std::vector<int> &vr, int maxRe, std::vector<  std::pair<BSDTS, int> > &vee){
		int i;
		if (maxRe < 0) return;
		vee.clear();
		int temp = maxRe - STC;
		for (i = 0; i < ve.size(); i++){
			if (vr[i] > STTC && vr[i] >= temp){
				vee.push_back(ve[i]);
			}
		}
		ve.swap(vee);
	}

	static void removeInDup(std::vector< std::pair<BSDTS, int> > &ve, std::vector<int> &vr, std::vector<int> &vr2, int maxRe, int maxVa, int sd, std::vector<  std::pair<BSDTS, int> > &vee){
		int i;
		if (maxRe < 0) return;
		vee.clear();
		int temp = maxVa - sd * STC;
		for (i = 0; i < ve.size(); i++){
			if (vr[i] > STTC && vr2[i] >= temp){
				vee.push_back(ve[i]);
			}
		}
		ve.swap(vee);
	}



	static bool sortBPMatch(const bp_match &a, const bp_match &b){
		return a.score < b.score;
	}


	static void removeLowMatch(std::vector<bp_match> &amatch, int& num, int ctc, std::vector<bp_match> &t){
		int i;
		unsigned int ms;

		num = 0;
		if (amatch.size() > 1){
			ms = std::min_element(amatch.begin(), amatch.end(), sortBPMatch)->score;
			int temp = ms + ctc;
			int tempt = ms + ULS;
			t.clear();
			for (i = 0; i < amatch.size(); i++){
				if (amatch[i].score <= temp){
					t.push_back(amatch[i]);
				}
				if (amatch[i].score <= tempt){
					num++;
				}
			}
			amatch.swap(t);
		}
		else{
			num = 1;
		}
	}

	static bool extSeed(const char* s1, int lentt, const char *s2, int lent, int s1b, int s1e, int s2b, int s2e, int len){
		if (len == 0) return true;
		int n = 0;
		while (s1b > 0 && s2b > 0){
			if (s1[--s1b] == s2[--s2b]){
				n++;
			}
			else{
				break;
			}
		}
		while (s1e < lentt && s2e < lent){
			if (s1[s1e++] == s2[s2e++]){
				n++;
			}
			else{
				break;
			}
		}
		return n >= len;
	}

	static int mstrncpy(std::string& target, const char* source, int l){

		target.resize(l);

		int len = 0;

		for (int i = 0; i < l && source[i] != '\0'; i++){
			target[i] = source[i];
			len++;
		}

		target.resize(len);

		return len;
	}

	static void mergeVector(std::vector<  std::pair<BSDTS, int> > &vlist, BSDTS* it, int l, std::vector< std::pair<BSDTS, int> > &temp){
		
		unsigned int i = 0, j = 0, k = 0;

		temp.resize(vlist.size() + it[0]);

		while (i < vlist.size() && j < it[0]){
			if (vlist[i].first <= it[j + 1]) {
				temp[k++] = vlist[i++];
			}
			else{
				temp[k] = std::make_pair(it[j + 1], l);
				j++;
				k++;
			}
		}

		while (i < vlist.size())
			temp[k++] = vlist[i++];
		while (j < it[0]){
			temp[k] = std::make_pair(it[j + 1], l);
			j++;
			k++;
		}

		vlist.swap(temp);

	}

}


class alignment
{
public:
	alignment();
	~alignment();

	static void splitRefMap(std::vector< std::vector<std::string> > *data, std::vector<SAMHEAD> *mp, const PARAMETERS *par, referenceGenomics *regs, alndt &alndata);
};
