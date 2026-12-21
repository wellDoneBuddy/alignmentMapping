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
	std::queue< std::vector< std::vector<std::string> > > *data;	
	std::vector< std::queue< std::vector<SAMHEAD> > > *wsdata;
	alndt *alndata;

	Mutex mt;
	Mutex wmt;
	PARAMETERS *par;
	referenceGenomics *regs;
	int dtcount;
	int stcount;
	int wtcount;
	int tn;

	std::vector< Mutex > *mutex;
	
}dInfo;
typedef struct {
	dInfo *data;	
	bool flag;

	int thid;
}wInfo;


//memory set, mod to loop, thread pool
CUT_THREADPROC pocessDt(void* lpParameter){
	wInfo *t = (wInfo *)lpParameter;	

	std::vector<SAMHEAD> tempout;
	std::vector< std::vector<std::string> > temp;

	while (true){
	
		t->data->mt.Lock();
		if (t->data->dtcount < 0){
			t->flag = true;
			t->data->stcount++;
		}
		t->data->mt.Unlock();

		temp.clear();
		int id = -1;

		t->data->mt.Lock();
		if (t->data->data->size() > 0){
			temp.swap(t->data->data->front());
			t->data->data->pop();
			t->data->dtcount--;
			id = t->data->wtcount;
			t->data->wtcount++;
		}
		t->data->mt.Unlock();

		if (temp.size() != 0){		

			//Sleep(0);

			alignment::splitRefMap(&temp, &tempout, t->data->par, t->data->regs, t->data->alndata[t->thid]);

			pmessage("Write Sam");
			t->data->wmt.Lock();

			//writeFile::writeLine(tempout);
			(*t->data->wsdata)[id % t->data->tn].push(tempout);

			t->data->wmt.Unlock();
			
		}	

		if (t->flag){
			break;
		}
	
	}
	CUT_THREADEND;
}

CUT_THREADPROC writeDt(void* lpParameter){
	dInfo *t = (dInfo *)lpParameter;
	bool end = false;
	int count = 0;
	std::vector<SAMHEAD> tempout;

	while (true){

		t->mt.Lock();
		if (t->stcount == t->tn){
            bool fs = true;
            for(int kk = 0; kk < (t->wsdata)->size(); kk++){
                    if((*t->wsdata)[kk].size() != 0){fs = false;}
            }
            if(fs)
			end = true;
		}
		t->mt.Unlock();

		if (end) break;

		tempout.clear();

		t->wmt.Lock();
		if ((*t->wsdata)[count % t->tn].size() != 0){
			tempout.swap((*t->wsdata)[count % t->tn].front());
			(*t->wsdata)[count % t->tn].pop();
			count++;
		}
		t->wmt.Unlock();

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
	std::queue< std::vector< std::vector<std::string> > > rdata;
	std::vector< Mutex > mutex(parameters->numThreads);
	alndt* alndata = new alndt[parameters->numThreads];//keep pointer
	std::vector< std::queue< std::vector<SAMHEAD> > > wsdata(parameters->numThreads);
	//std::vector<alndt> alndata(parameters->numThreads);//shallow copy:=, depy copy:memcpy, vector for reduplecation copy
	dInfo dinfo;
	dinfo.dtcount = 0;
	dinfo.stcount = 0;
	dinfo.wtcount = 0;
	dinfo.data = &rdata;
	dinfo.mutex = &mutex;
	dinfo.par = parameters;
	dinfo.tn = parameters->numThreads;
	dinfo.regs = &refg;
	dinfo.wsdata = &wsdata;
	dinfo.alndata = alndata;

	pmessage("Create Thread...");

	wInfo *info = new wInfo[parameters->numThreads];
	CUTThread *hThead = new CUTThread[parameters->numThreads];
	for (int i = 0; i < parameters->numThreads; i++){
		info[i].data = &dinfo;
		info[i].flag = false;
		info[i].thid = i;
		
		hThead[i] = cutStartThread(pocessDt, &info[i]);
	}
	CUTThread wThead = cutStartThread(writeDt, &dinfo);

	std::vector< std::vector<std::string> > tempd(parameters->mem);



	bool end = true;
	while (true){

		if (!end){
			dinfo.mt.Lock();
			dinfo.dtcount--;
			dinfo.mt.Unlock();
			break;
		}

		bool readf = false;

		dinfo.mt.Lock();
		if (dinfo.data->size() < parameters->numThreads * 2){
			readf = true;
		}
		dinfo.mt.Unlock();

		if (readf){
			pmessage("Read FQ/FA...");
			for (int j = 0; j < parameters->mem; j++){
				if (!readFile::readLine(tempd[j])){
					end = false;
					break;
				}
			}

			dinfo.mt.Lock();
			dinfo.data->push(tempd);
			dinfo.dtcount++;
			dinfo.mt.Unlock();

		}

		Sleep(2);	

	}



	pmessage("Wait Thread...");
	for (int i = 0; i < parameters->numThreads; i++){
		cutEndThread(hThead[i]);
	}
	cutEndThread(wThead);


	delete[]info;
	delete[]hThead;
	delete[]alndata;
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
