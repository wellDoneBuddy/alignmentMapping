#include "tmulticast.h"

#include "multithreading.h"

#include "hashStr.h"
#include "alignment.h"

#include <queue>


PARAMETERS* tmulticast::parameters = NULL;



typedef struct {
	std::vector< std::vector<std::string> > *data;
	std::vector<SAMHEAD> *mp;
	PARAMETERS *par;
	referenceGenomics *regs;
	alndt alndata;
	int id;
}threadInfo;
CUT_THREADPROC MyThread(void* lpParameter){
	threadInfo *t = (threadInfo *)lpParameter;
	alignment::splitRefMap(t->data, t->mp, t->par, t->regs, t->alndata);
	CUT_THREADEND;
}







typedef struct {
	std::map<int, std::vector<SAMHEAD> > *wsdata;

	Mutex mt;
	Mutex wmt;

	PARAMETERS *par;
	referenceGenomics *regs;

	int stcount;
	int wtcount;

	bool end;


	Mutex  *mutex;
	
}dInfo;
typedef struct {
	dInfo *data;	
	int thid;
	
}wInfo;


//memory set, mod to loop, thread pool
CUT_THREADPROC pocessDt(void* lpParameter){	

	wInfo *t = (wInfo *)lpParameter;	

	std::vector< std::vector<std::string> > rdata(t->data->par->mem);

	std::vector<SAMHEAD> tempout;

	alndt alndata;

	bool end = false;

	int id = -1;

	while (true){

		pmessage("Read FQ/FA...");
		t->data->mt.Lock();	
		for (long j = 0; j < t->data->par->mem; j++){
			if (!readFile::readLine(rdata[j])){
				end = true;
				break;
			}
		}
		if (rdata[0][0].size() != 0){
			id = t->data->stcount;
			t->data->stcount++;
		}
		t->data->mt.Unlock();


		if (rdata[0][0].size() != 0){

			t->data->wmt.Lock();
			t->data->wtcount++;
			t->data->wmt.Unlock();
			

			alignment::splitRefMap(&rdata, &tempout, t->data->par, t->data->regs, alndata);


			pmessage("Write Sam");

			t->data->mutex[id%t->data->par->numThreads].Lock();

			//writeFile::writeLine(tempout);
			t->data->wsdata[id%t->data->par->numThreads][id] = tempout;

			t->data->mutex[id%t->data->par->numThreads].Unlock();
			
		}	


		if (end){
			t->data->wmt.Lock();
			if (t->data->end){
				t->data->wtcount--;
				t->data->end = false;
			}
			t->data->wmt.Unlock();

			break;
		}

		Sleep(2);
	
	}	
	
	CUT_THREADEND;
}

CUT_THREADPROC writeDt(void* lpParameter){
               
	dInfo *t = (dInfo *)lpParameter;
	bool end = false;
	int count = 0;
	std::vector<SAMHEAD> tempout;

	while (true){

		t->wmt.Lock();
		if (t->wtcount < 0){
			end = true;
		}
		t->wmt.Unlock();

		if (end) break;

		tempout.clear();

		t->mutex[count%t->par->numThreads].Lock();
		if (t->wsdata[count%t->par->numThreads].find(count) != t->wsdata[count%t->par->numThreads].end()){

			t->wmt.Lock();
			t->wtcount--;
			t->wmt.Unlock();

			tempout.swap(t->wsdata[count%t->par->numThreads][count]);
			t->wsdata[count%t->par->numThreads].erase(count);
			count++;
		}
		t->mutex[count%t->par->numThreads].Unlock();

		if (tempout.size() != 0){
			writeFile::writeLine(tempout);
		}

		Sleep(1);

	}
	
	CUT_THREADEND;
}



void tmulticast::process(referenceGenomics& refg){

	pmessage("Alignment Init");

	SAMP samp(parameters);

	samp.reflen.clear();
	samp.refname.clear();
	std::ifstream ifs;
	ifs.open(estring_replace(parameters->reference, ".", ".stat").c_str());
	if (ifs){
		while (!ifs.eof()){
			std::string line;
			std::getline(ifs, line);
			if (line.size() == 0) continue;
			std::vector<std::string> t = split(line, "\t");
			if (t[0] != "TOTAL"){
				samp.refname.push_back(t[0]);
				samp.reflen.push_back(atoll(t[1].c_str()));
			}
		}
	}
	else{
		emessage("Please Build Index", 1);
	}
	ifs.close();

	samp.pg_cl = parameters->commendLine;

	unsigned int rgid = BKDRHash(parameters->commendLine.c_str());
	char rgidc[255];
	itoaa(rgid, rgidc, 10);
	samp.rgid = std::string("RG") + rgidc;

	pmessage("Alignment Init Done");


	pmessage("Alignment Open File");
	std::ofstream smout;
	if (parameters->isprint){
		writeFile::out = &std::cout;
		writeFile::fp = stdout;
	}
	else{

		std::string tpath, tfile;
		pathAFile(parameters->inputFile, tpath, tfile);
		smout.open((parameters->outputPath + FLSP + estring_replace(tfile, ".gz", ".sam")).c_str());
		if (!smout){
			emessage("Can't Write Sam File", 0);
		}
		writeFile::out2 = &smout;
		writeFile::fp = fopen((parameters->outputPath + FLSP + estring_replace(tfile, ".gz", ".sam")).c_str(), "w");
	}
	readFile::openfile();


	pmessage("Alignment Write Head");
	writeFile::printHeader(samp);
	pmessage("Alignment Write Head Done");


	pmessage("Alignment...");





#ifdef THODER

	//*
	std::map<int, std::vector<SAMHEAD> > * wdata = new std::map<int, std::vector<SAMHEAD> >[parameters->numThreads];
    Mutex * mutex = new Mutex[parameters->numThreads];
	dInfo dinfo;

	dinfo.stcount = 0;
	dinfo.wtcount = 0;

	dinfo.end = true;

	dinfo.par = parameters;
	dinfo.regs = &refg;

	dinfo.mutex = mutex;
	dinfo.wsdata = wdata;

	pmessage("Create Thread...");

	wInfo *info = new wInfo[parameters->numThreads];
	CUTThread *hThead = new CUTThread[parameters->numThreads];
	for (int i = 0; i < parameters->numThreads; i++){
		info[i].data = &dinfo;
		info[i].thid = i;
		
		hThead[i] = cutStartThread(pocessDt, &info[i]);
	}
	CUTThread wThead = cutStartThread(writeDt, &dinfo);


	pmessage("Wait Thread...");
	for (int i = 0; i < parameters->numThreads; i++){
		cutEndThread(hThead[i]);
	}
	cutEndThread(wThead);


	delete[]info;
	delete[]hThead;
	
	delete[] wdata;
	delete[] mutex;
	//*/
	
	



#else

	//*
	threadInfo *info = new threadInfo[parameters->numThreads];
	CUTThread *hThead = new CUTThread[parameters->numThreads];
	std::vector< std::vector< std::vector<std::string> > > data(parameters->numThreads, (std::vector< std::vector<std::string> >(parameters->mem)));
	std::vector< std::vector<SAMHEAD> > mp(parameters->numThreads);
	int i, j;
	bool end = true;
	while (end){

		pmessage("Read FQ/FA...");
		for (i = 0; i < parameters->numThreads; i++)
		{
			for (j = 0; j < parameters->mem; j++){
				if (!readFile::readLine(data[i][j])){
					end = false;
					break;
				}
			}
		}

		pmessage("Create Thread...");
		for (i = 0; i < parameters->numThreads; i++)
		{
			info[i].data = &data[i];
			info[i].mp = &mp[i];
			info[i].id = i;
			info[i].par = parameters;
			info[i].regs = &refg;
			hThead[i] = cutStartThread(MyThread, &info[i]);
		}

		pmessage("Wait Thread...");
		for (i = 0; i < parameters->numThreads; i++)
		{
			cutEndThread(hThead[i]);
		}

		pmessage("Write Sam");
		for (i = 0; i < parameters->numThreads; i++)
		{
			writeFile::writeLine(mp[i]);
		}

	}

	delete[]info;
	delete[]hThead;
	//*/
#endif



	pmessage("Alignment Done");

	pmessage("Alignment Close File");
	readFile::closefile();
	if (!parameters->isprint){
		if (writeFile::fp != NULL)
			fclose(writeFile::fp);
		writeFile::out2->close();
	}

	return;
}

tmulticast::tmulticast()
{
}

tmulticast::~tmulticast()
{
}
