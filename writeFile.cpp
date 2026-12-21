#include "writeFile.h"

PARAMETERS* writeFile::parameters = NULL;
std::ostream * writeFile::out = NULL;
std::ofstream * writeFile::out2 = NULL;
FILE * writeFile::fp = NULL;

//boost::shared_mutex * fftRegister::fftmutex = new boost::shared_mutex();
Mutex * writeFile::tmutex = new Mutex();


void writeFile::printHeader(const SAMP &samp)
{

	//*
	std::ostream * tout = NULL;
	if (out != NULL){
		tout = out;
	}
	else if (out2 != NULL){
		tout = out2;
	}
	if (tout != NULL){
		*tout << "@HD\tVN:" << samp.version;

		if (!samp.issort)
			*tout << "\tSO:unsorted\n";
		else
			*tout << "\tSO:coordinate\n";

		for (size_t i = 0; i < samp.refname.size(); i++) {
			*tout << "@SQ\tSN:" << samp.refname[i] << "\tLN:" << samp.reflen[i] << "\n";
		}

		if (!samp.rgid.empty()) {
			*tout << "@RG\t" << samp.rgid << "\t" << samp.rgs << "\n";
		}

		*tout << "@PG\tID:" << samp.pg_id << "\tPN:" << samp.pg_pn;
		*tout << "\tVN:" << samp.pg_vn << "\tCL:\"" << samp.pg_cl << "\"\n";
	}
	//*/

	

	/*
	fprintf(fp, "@HD\tVN:%s", samp.version.c_str());

	if (!samp.issort)
		fprintf(fp, "\tSO:unsorted\n");
	else
		fprintf(fp, "\tSO:coordinate\n");


	for (size_t i = 0; i < samp.refname.size(); i++) {
		fprintf(fp, "@SQ\tSN:%s\tLN:%u\n", samp.refname[i].c_str(), samp.reflen[i]);
	}

	if (!samp.rgid.empty()) {
		fprintf(fp, "@RG\t%s\t%s\n", samp.rgid.c_str(), samp.rgs.c_str());
	}

	fprintf(fp, "@PG\tID:%s\tPN:%s\tVN:%s\tCL:\"%s\"\n", samp.pg_id.c_str(), samp.pg_pn.c_str(), samp.pg_vn.c_str(), samp.pg_cl.c_str());
	//*/

}



void writeFile::writeLine(const std::vector<SAMHEAD> &lines){
	tmutex->Lock();
	//fftmutex->lock();

	std::stringstream ss;

	//*
	std::ostream * tout = NULL;
	if (out != NULL){
		tout = out;
	}else if (out2 != NULL){
		tout = out2;
	}
	if (tout != NULL){
		for (int i = 0; i < lines.size(); i++){

			const SAMHEAD  &value = lines[i];

			bool flag = false;

			if (parameters->outputType == 0) flag = true;
			else if (parameters->outputType == 1 && value.flag != 4) flag = true;
			else if (parameters->outputType == 2 && value.flag != 4 && value.XT.rfind('U') != std::string::npos) flag = true;
			else if (parameters->outputType == 3 && value.flag == 4) flag = true;

			if (flag){
				ss << value;
			}

		}
		*tout << ss.str();
	}
	//*/


	//fftmutex->unlock();
	tmutex->Unlock();
}



