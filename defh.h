#pragma once


#pragma warning(disable:4996)


#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cstdio>
#include <cstdarg>
#include <exception> 
#include <ctime>
#include <limits.h>

#include <assert.h>

#include <cstring>        // for strcpy(), strcat()


//SE\PE, dna\rna
//short alignment\long alignment
//accurate and fast and less memory
//multithread or gpu mode or sse or fpga
//global->local,backtracking
//forward\reverse


#define NOBIG
#ifdef NOBIG
#define BSDTS unsigned int
#else
#define BSDTS unsigned long long
#endif




//#define DEBUG // debug

#define THODER

#define FASTED//use sse or not


#define CLEN 3 // cut len


#define MRATE 1.5 // seed len

const static float Erate = 1.0;//dp rate

#define EXP 2.71828
#define PI 3.1415926

//edit distance:smith waterman
#define MA2  4
#define MISM2 -1
#define GP2 -4
#define GPEXT2 -2

//edit distance:needleman
#define MA1  0
#define MISM1 4
#define GP1 1


#define DUPC_ 20// >= 10

#define CNMC 2000

#define CCP 0//0, 1, 2


////////////////////////////////////////////////////////////
#define ETHV 2.7//error threshold//3
#define GAPV 2.7//gap threshold//3


#define DFER 0.05//default error
#define DFGP 0.05//default gap


#define WITHERROR 0 // without error or with error, 0,1

#if WITHERROR == 0
#define MY 1 //1 for seed, 2 for SmithWaterman 
#else
#define MY 2 //2 for SmithWaterman
#endif

#define DUPC 3// mu + DUPC*segma, 6, 100

#define CTC 0 //bit vector best + second best, 0 , 1
////////////////////////////////////////////////////////////


#define STC 2 //seed best + second best,2 or 4

#define STTC 0 // bit vector down

#define ULS 1//unique length

#define UR 3//unique score

#define CUTMIS 0//0 for allError or 1 for resultLen

#define DIVD 4 //build library, move step seed/DIVD, <=seeddown 

#define RMDPS 1.0//remove duplecation of match pos;

#define MAXLEN 40 // maxseedlength, for short align; long align

#define MAXLEN2 50 // < 32

#define BUFFSIZE 2048




typedef struct{
	std::string option;
	std::string inputFile; // -f : fasta or fastq, gz or txt->sam || reference fasta
	std::string outputPath;
	std::vector<std::string> inputFiles; // fastqs....loop 0...i, i=i-1;
	std::string reference;

	float mismatchRate;// -m
	float inDelRate;// -i
	short seed;// -s
	int mlen;
	int qualf;// map score, affect by read length, error rate, mismatch, gap and other, unique and so on

	bool sm;//if save map information
	bool sd;//if save depth information
	bool sc;//if save coverage information

	unsigned int mem;// set memory
	int numThreads;// -t

	bool isprint;

	bool type; // 0 for DNA/ 1 for RNA///////////////////////
	
	int ifclip; // soft clip/////////////////////////////////
	int outputType;


	const static int mlendown = 12;//mimi length


	const static int seeddown = 4;
	const static int seedup = 15;


	BSDTS **nnhashTable;
	BSDTS ** nnnhashTable;


	double mu;
	double segma;
	unsigned int maxc;


	std::string version;
	std::string exepath;
	std::string exefile;
	std::string commendLine;
} PARAMETERS;



#ifndef WIN32 
	#define Sleep(n) usleep(n * 1000)
	#define FLSP "/"
static inline void   itoaa(   unsigned   long   val,   char   *buf,   unsigned   radix   )   
{   
                char   *p;                                 /*   pointer   to   traverse   string   */   
                char   *firstdig;                   /*   pointer   to   first   digit   */   
                char   temp;                             /*   temp   char   */   
                unsigned   digval;                 /*   value   of   digit   */   

                p   =   buf;   
                firstdig   =   p;                       /*   save   pointer   to   first   digit   */   

                do   {   
                        digval   =   (unsigned)   (val   %   radix);   
                        val   /=   radix;               /*   get   next   digit   */   

                        /*   convert   to   ascii   and   store   */   
                        if   (digval   >   9)   
                                *p++   =   (char)   (digval   -   10   +   'a');     /*   a   letter   */   
                        else   
                                *p++   =   (char)   (digval   +   '0');               /*   a   digit   */   
                }   while   (val   >   0);   

                /*   We   now   have   the   digit   of   the   number   in   the   buffer,   but   in   reverse   
                      order.     Thus   we   reverse   them   now.   */   

                *p--   =   '\0';                         /*   terminate   string;   p   points   to   last   digit   */   

                do   {   
                        temp   =   *p;   
                        *p   =   *firstdig;   
                        *firstdig   =   temp;       /*   swap   *p   and   *firstdig   */   
                        --p;   
                        ++firstdig;                   /*   advance   to   next   two   digits   */   
                }   while   (firstdig   <   p);   /*   repeat   until   halfway   */   
}
#else
	#define FLSP "\\"
#endif



////////////////////////////////////////////////////////
#define MIST 1 // mismatch type
#define INST 2 //insert type
#define DELT 3 // delete type

#define SAM_FMD   0 // forward 
#define SAM_FPD   1 // paired
#define SAM_FPP   2 // properly paired
#define SAM_FSU   4 // self-unmapped
#define SAM_FMU   8 // mate-unmapped
#define SAM_FSR  16 // self on the reverse strand
#define SAM_FMR  32 // mate on the reverse strand
#define SAM_FR1  64 // this is read one
#define SAM_FR2 128 // this is read two
#define SAM_FSC 256 // secondary alignment

typedef struct SAMH{

	 std::string seqid; // sequence id
	 int flag; // flag
	 std::string chromname; // chormname
	 BSDTS pos; // position
	 BSDTS pos2;
	 float mapq; // map quality, use smith waterman max score, length, sum...
	 float mapq2;
	 short score; // alignment score
	 short score2; // alignment score
	 std::string refs; // reference str
	 std::string cigar; //cigar string : M D I = X S H P
	 std::string mateid; //mate name
	 BSDTS matepos; // mate position
	 BSDTS isize; //mate lenghth
	 std::string read; // sequence read
	 std::string seqq; //sequence quality
	 
	 std::string cut1s;
	 std::string cut2s;

	 unsigned int numHit;


	 //options
	 std::string XT;// XT:i: Timing
	 std::string X0; //X0:i : Number of best hits
	 std::string X1; // X1:i: Number of sub-optimal best hits
	 std::string XM; // XM:i: Number of mismatches in the alignment
	 std::string XO; // XO:i: Number of gap opens
	 std::string XG; // XG:i: Number of gap extensions (incl. opens)
	 std::string MD; // MD:Z: String for mms. [0-9]+(([A-Z]|\^[A-Z]+)[0-9]+)*2
	 std::string NM; // NM:i: Edit dist. to the ref, Ns count, clipping doesn't
	 std::string XN;// XN:i: Number of ambiguous bases in the referenece

	 std::string XA; // addition hit pos
	 std::string XS;// XS:i: Suboptimal alignment score
	 std::string AS;// AS:i: Alignment score generated by aligner
	 std::string ZT; // ZT:Z: Extra features for MAPQ estimation
	 std::string ZS;// ZS:i: Pseudo-random seed for read
	 std::string YS; //Alignment score of opposite mate
	 std::string YN; // Yn:i: Perfect score for this mate
	 std::string ZN; // ZN:i: Minimum valid score for opposite mate
	 std::string ZM; // ZM:Z: Print FM index op string for best-first search
	 std::string YI;// YI:i: Suboptimal alignment score
	 std::string ZP; // ZP:i: Score of best concordant paired-end alignment
	 std::string ZU; // ZU:i: Score of best unpaired alignment
	 std::string XD; // XD:i: Extend DPs
	 std::string XU;// XU:i: Extend ungapped tries
	 std::string YE; // YE:i: Streak of failed DPs at end
	 std::string YL; // YL:i: Longest streak of failed DPs
	 std::string YU; // YU:i: Index of last succesful DP
	 std::string XP; // XP:Z: String describing seed hits
	 std::string YR; // YR:i: Redundant seed hits
	 std::string ZB; // ZB:i: Ftab ops for seed alignment
	 std::string ZR; // ZR:Z: Redundant path skips in seed alignment
	 std::string ZF; // ZF:i: FM Index ops for seed alignment
	 std::string ZI; // ZI:i: Seed extend loop iterations

	 std::string DG; //fastq use DirectAlignment to generate

public:
	void reset(){
		flag = SAM_FSU; // flag
		chromname = "*"; // chormname
		pos = 0; // position
		mapq = 0; // map quality

		score = 10000; // trackback score
		score2 = 10000; // alignment score

		cigar = "*"; //cigar string
		mateid = "*"; //mate name
		matepos = 0; // mate position
		isize = 0; //mate lenghth
		refs = "";		

		cut1s = "";
		cut2s = "";

		X0 = "X0:i:";
		X1 = "X1:i:";
		ZT = "ZT:Z:";
		AS = "AS:i:";
		XA = "XA:i:";
		XS = "XS:i:";
		XN = "XN:i:";
		XM = "XM:i:";
		XO = "XO:i:";
		XG = "XG:i:";
		NM = "NM:i:";
		MD = "MD:Z:";
		YS = "YS:i:";
		YN = "YN:i:";
		ZN = "ZN:i:";
		ZS = "ZS:i:";
		YI = "YI:Z:";
		ZP = "ZP:i:";
		ZU = "ZU:i:";
		XT = "XT:A:";
		XD = "XD:i:";
		XU = "XU:i:";
		YE = "YE:i:";
		YL = "YL:i:";
		YU = "YU:i:";
		YR = "YR:i:";
		ZB = "ZB:i:";
		ZR = "ZR:Z:";
		ZF = "ZF:i:";
		ZM = "ZM:Z:";
		ZI = "ZI:i:";

		DG = "DP:i:";

		XP = "XP:P:"; ////////////////////////////////////////////
	}

	 SAMH(){
		 init();
	 }

	 void init(){
		 seqid = "*"; // sequence id
		 read = "*"; // sequence read
		 seqq = "*"; //sequence quality		

		 pos2 = 0;
		 mapq2 = 0;

		 numHit = 0;

		 reset();
	 }

	 friend std::ostream &operator<<(std::ostream &out, const SAMH& value){
		 if (value.seqid.size() != 0 && value.seqid != "*"){

			 out << value.seqid.substr(1) << "\t" << value.flag << "\t" << value.chromname << "\t" << value.pos << "\t" << value.mapq
				 << "\t" << value.cigar << "\t" << value.mateid << "\t" << value.matepos << "\t" << value.isize << "\t" << value.read
				 << "\t" << value.seqq;


			 std::string tempt("");

			 if (value.XT.size() != 5 && value.XT.size() != 0)
				 tempt += "\t" + value.XT;
			 if (value.NM.size() != 5 && value.NM.size() != 0)
				 tempt += "\t" + value.NM;
			 if (value.X0.size() != 5 && value.X0.size() != 0)
				 tempt += "\t" + value.X0;
			 if (value.X1.size() != 5 && value.X1.size() != 0)
				 tempt += "\t" + value.X1;
			 if (value.XM.size() != 5 && value.XM.size() != 0)
				 tempt += "\t" + value.XM;
			 if (value.XO.size() != 5 && value.XO.size() != 0)
				 tempt += "\t" + value.XO;
			 if (value.XG.size() != 5 && value.XG.size() != 0)
				 tempt += "\t" + value.XG;
			 if (value.XN.size() != 5 && value.XN.size() != 0)
				 tempt += "\t" + value.XN;
			 if (value.MD.size() != 5 && value.MD.size() != 0)
				 tempt += "\t" + value.MD;
			 if (value.DG.size() != 5 && value.DG.size() != 0)
				 tempt += "\t" + value.DG;
			 if (value.XA.size() != 5 && value.XA.size() != 0)
				 tempt += "\t" + value.XA;
			 if (value.XS.size() != 5 && value.XS.size() != 0)
				 tempt += "\t" + value.XS;

			 /////////////////////////////////////////////////////
			 if (value.ZI.size() != 5 && value.ZI.size() != 0)
				 tempt += "\t" + value.ZI;
			 /////////////////////////////////////////////////////



			 tempt += "\n";

			 out << tempt;
		 }
		 return out;
	 }

	friend std::ostream &operator<<(std::ostream &out, const std::vector<SAMH>& values){

		std::stringstream ss;

		for (int i = 0; i < values.size(); i++){

			const SAMH& value = values[i];

			if (value.seqid.size() != 0 && value.seqid != "*" &&  value.read.size() != 0 && value.read != "*"){

				ss << value.seqid << "\t" << value.flag << "\t" << value.chromname << "\t" << value.pos << "\t" << value.mapq
					<< "\t" << value.cigar << "\t" << value.mateid << "\t" << value.matepos << "\t" << value.isize << "\t" << value.read
					<< "\t" << value.seqq;

				std::string tempt("");

				if (value.XT.size() != 5 && value.XT.size() != 0)
					tempt += "\t" + value.XT;
				if (value.NM.size() != 5 && value.NM.size() != 0)
					tempt += "\t" + value.NM;
				if (value.X0.size() != 5 && value.X0.size() != 0)
					tempt += "\t" + value.X0;
				if (value.X1.size() != 5 && value.X1.size() != 0)
					tempt += "\t" + value.X1;
				if (value.XM.size() != 5 && value.XM.size() != 0)
					tempt += "\t" + value.XM;
				if (value.XO.size() != 5 && value.XO.size() != 0)
					tempt += "\t" + value.XO;
				if (value.XG.size() != 5 && value.XG.size() != 0)
					tempt += "\t" + value.XG;
				if (value.XN.size() != 5 && value.XN.size() != 0)
					tempt += "\t" + value.XN;
				if (value.MD.size() != 5 && value.MD.size() != 0)
					tempt += "\t" + value.MD;
				if (value.DG.size() != 5 && value.DG.size() != 0)
					tempt += "\t" + value.DG;
				if (value.XA.size() != 5 && value.XA.size() != 0)
					tempt += "\t" + value.XA;
				if (value.XS.size() != 5 && value.XS.size() != 0)
					tempt += "\t" + value.XS;

				/////////////////////////////////////////////////////
				if (value.ZI.size() != 5 && value.ZI.size() != 0)
					tempt += "\t" + value.ZI;
				/////////////////////////////////////////////////////


				tempt += "\n";

				ss << tempt;
			}

		}

		out << ss.str();

		return out;
	}

} SAMHEAD;

typedef struct SAMPR{
	std::vector<std::string> refname;
	std::vector<BSDTS> reflen;

	std::string version;

	bool issort;

	std::string pg_id;
	std::string pg_pn;
	std::string pg_vn;
	std::string pg_cl;

	std::string rgid;
	std::string rgs;

	bool printHd;
	bool printSq;
	bool printPg;
	SAMPR(PARAMETERS *par){
		refname.push_back("test");
		reflen.push_back(0);
		version = "1.0";//sam version
		pg_id = "DirectAlignment";
		pg_pn = "DirectAlignment";
		pg_vn = par->version;//program version
		pg_cl = "pg_cl";
		rgid = "rgid";
		rgs = "readGroupID";
		printHd = true;
		printSq = true;
		printPg = true;
		issort = false;// unsorted, coordinate(by reference name and pos)
	}
} SAMP;





////////////////////////////////////////////////////////////////////////////////////////////
template<typename T>
static inline bool isNormalNumber(T n){
	return !(std::isnan(n) || std::isinf(n));
}

template<typename T>
static inline T myround(T val)
{
    return (val> 0.0) ? floor(val+ 0.5) : ceil(val- 0.5);
}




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

static std::string string_replace(const std::string &s, const std::string &s2, const std::string &s3)
{
	std::string s1 = s;
	std::string::size_type pos = 0;
	std::string::size_type a = s2.size();
	std::string::size_type b = s3.size();
	while ((pos = s1.find(s2, pos)) != std::string::npos)
	{
		s1.replace(pos, a, s3);
		pos += b;
	}
	return s1;
}

static void pathAFile(const std::string &s, std::string &path, std::string &file){
	if (s.find(FLSP) == std::string::npos){
		file = s;
		path = std::string(".") + FLSP;
		return;
	}
	else if (s.find(FLSP) != std::string::npos){
		path = s.substr(0, s.rfind(FLSP));
		file = s.substr(s.rfind(FLSP) + 1);
	}
	return;
}

static std::string estring_replace(const std::string &s, const std::string &ss, const std::string& sss){
	if (s.find(ss) != std::string::npos){
		size_t pos = s.rfind(ss);
		return s.substr(0, pos) + sss;
	}
	else{
		return s + sss;
	}
}


////////////////////////////////////////////////////////////////////////////////////
#define SYSPAUSE printf("Press Enter Any Key To Continue..."); fgetc(stdin);
#define FREEMEMORYC(PTR) free(PTR); PTR=NULL
#define FREEMEMORYCPP(PTR) delete[] PTR; PTR=NULL
static void* xwb_malloc(void *ptr, size_t sz) {//sz = n * sizeof(element)
	ptr = malloc(sz);
	assert(ptr != NULL);
	return ptr;
}
static void* xwb_realloc(void *ptr, size_t sz) {//sz = n * sizeof(element)
	ptr = realloc(ptr, sz);
	assert(ptr != NULL);
	return ptr;
}
static void* xwb_calloc(void *ptr, size_t nelem, size_t sz) {
	ptr = calloc(nelem, sz);
	assert(ptr != NULL);
	return ptr;
}
static void* xwb_new(void *ptr, size_t sz) {//sz = n * sizeof(element)
	ptr = (void*)(new char[sz]);
	assert(ptr != NULL);
	return ptr;
}



/////////////////////////////////////////////////////////////////////////////////
#ifdef WIN32
#include <io.h>
#include <direct.h> 
#else
#include <unistd.h>
#include <sys/stat.h>
#endif
static bool  make_dir(const std::string& pathName)
{
#ifdef WIN32  
	if (::_mkdir(pathName.c_str()) < 0)
	{
		std::cerr << "create path error" << std::endl;
		return false;
	}
#else  // Linux  
	if (::mkdir(pathName.c_str(), S_IRWXU | S_IRGRP | S_IXGRP) < 0)
	{
		std::cerr << "create path error" << std::endl;
		return false;
	}
#endif  

	return true;
}
static void copy(const char* src, const char* dst)
{
	std::ifstream in(src, std::ios::binary);
	std::ofstream out(dst, std::ios::binary);
	if (!in.is_open()) {
		std::cerr << "Error : open file " << src << std::endl;
		exit(EXIT_FAILURE);
	}
	if (!out.is_open()) {
		std::cerr << "Error : open file " << dst << std::endl;
		exit(EXIT_FAILURE);
	}
	if (src == dst) {
		std::cerr << "Error : the src file can't be same with dst file" << std::endl;
		exit(EXIT_FAILURE);
	}
	char buf[2048];
	while (in)
	{
		//read\B4\D3in\C1\F7\D6ж\C1ȡ2048\D7ֽڣ\AC\B7\C5\C8\EBbuf\CA\FD\D7\E9\D6У\ACͬʱ\CEļ\FEָ\D5\EB\CF\F2\BA\F3\D2ƶ\AF2048\D7ֽ\DA
		//\C8\F4\B2\BB\D7\E32048\D7ֽ\DA\D3\F6\B5\BD\CEļ\FE\BD\E1β\A3\AC\D4\F2\D2\D4ʵ\BC\CA\CC\E1ȡ\D7ֽڶ\C1ȡ\A1\A3
		in.read(buf, 2048);
		//gcount()\D3\C3\C0\B4\CC\E1ȡ\B6\C1ȡ\B5\C4\D7ֽ\DA\CA\FD\A3\ACwrite\BD\ABbuf\D6е\C4\C4\DA\C8\DDд\C8\EBout\C1\F7\A1\A3
		out.write(buf, in.gcount());
	}
	in.close();
	out.close();
}
static bool isFile(const char* file){
#ifdef WIN32 
	if ((_access(file, 0)) != -1)
	{
		return true;
	}
	return false;
#else 
	if ((access(file, 0)) != -1)
	{
		return true;
	}
	return false;
#endif
}
static bool renameFile(const char* file, const char* newfile){
	if (!std::rename(file, newfile))
	{
		return false;
	}
	return true;
}



static std::string getTime()
{
	time_t timep;
	time(&timep);
	char tmp[512];
	strftime(tmp, sizeof(tmp), "%Y-%m-%d %H:%M:%S", localtime(&timep));
	return std::string(tmp);
}

static void pmessage(const char* in){
	std::cerr << getTime() << " Message : " << in << std::endl;
}

static void emessage(const char* in, short id){
	std::cerr << getTime() << " Error Exit : " << in << "(code:" << id << ")" << std::endl;
	exit(id);
}

static void wmessage(const char* in){
	std::cerr << getTime() << " Warning : " << in << std::endl;
}

static void amessage(const char* in){
	std::cerr << getTime() << " Abort : " << in << std::endl;
	abort();
}


static unsigned int random(double start, double end)
{

     //time_t t; not same seed
	//srand((unsigned)time(&t));
	//std::srand(std::time(0));

	//srand((unsigned)time(NULL)); same seed 

	return (unsigned int)(start + (end - start)*rand() / (RAND_MAX + 1.0));
}

class CountTime{
public:
	CountTime(){
		totalTime = 0;
	}
public:
	void begin(){
		start = clock();
	}
	void end(){
		finish = clock();
		duration = (double)(finish - start) / CLOCKS_PER_SEC;
		fprintf(stderr, "%s Total cost %f seconds\n", getTime().c_str(), duration);
	}
	void oneEnd(){
		finish = clock();
		totalTime += (double)(finish - start) / CLOCKS_PER_SEC;
	}
	void print(std::string me){
		fprintf(stderr, "%s %s cost %f seconds\n", getTime().c_str(), me.c_str(), totalTime);
		totalTime = 0;
	}
private:
	clock_t start, finish;
	double duration;
	double totalTime;
};
