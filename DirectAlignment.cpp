// DirectAlignment.cpp : 定义控制台应用程序的入口点。
//



#include "defh.h"


#include "readFile.h"
#include "writeFile.h"
#include "alignment.h"
#include "buildIndex.h"
#include "tmulticast.h"
#include "referenceLB.h"

#include "tinyxml2.h"

#ifdef WIN32
#include<Windows.h>
#include <Psapi.h>
#endif
#ifdef LINUX
#include<sys/sysinfo.h>
#endif
int get_CPU_core_num()
{
#if defined(WIN32)
	SYSTEM_INFO info;
	GetSystemInfo(&info);
	return info.dwNumberOfProcessors;
#elif defined(LINUX) || defined(SOLARIS) || defined(AIX)
	return get_nprocs();
#else
	return 2;
#endif
}





#define PROGRAM_VERSION "v0.8.8"

void Help(PARAMETERS *par){

	std::cout << "DirectAlignment Help" << std::endl;
	std::cout << "Usage :\n\t--DirectAlignment.exe [OPTION] [PARAMETERS]\n" << std::endl;
	std::cout << "\tOPTION :" << std::endl;
	std::cout << "\tbuild      : build reference index" << std::endl;
	std::cout << "\talign      : align sequences to reference" << std::endl;
	std::cout << "\tconfig     : configure parameters\n" << std::endl;

	std::cout << "\tbuild : PARAMEERS" << std::endl;
	std::cout << "\t-F STR      input fasta file of reference[*]" << std::endl;
	std::cout << "\t-S INT      input seed length\n" << std::endl;

	std::cout << "\talign : PARAMEERS" << std::endl;
	std::cout << "\t-T INT      set the max number of thread[curentCORE]" << std::endl;
	std::cout << "\t-F STR      input fasta / fastq file[*]" << std::endl;
	std::cout << "\t-B STR      input mate fasta / fastq for pair-end map[NotReady]" << std::endl;
	std::cout << "\t-D INT      mode, 0 for short align or 1 for long align[0,NotReady]" << std::endl;
	std::cout << "\t-R STR      input reference file[*]" << std::endl;
	std::cout << "\t-O STR      output result path" << std::endl;
	std::cout << "\t-M FLOAT    input mismatch rate[0.05]" << std::endl;
	std::cout << "\t-I FLOAT    input gap / indel rate for deletion and insertion[0.05]" << std::endl;
	std::cout << "\t-S INT      input seed length[" << PARAMETERS::seeddown << "-" << PARAMETERS::seedup << "]" << std::endl;
	std::cout << "\t-L INT      input min read length[>=" << PARAMETERS::mlendown<<"]" << std::endl;
	std::cout << "\t-Q INT      input unique map quality " << std::endl;
	std::cout << "\t-K INT      0 for hard clip, 1 for no clip[0]" << std::endl;
	std::cout << "\t-U INT      0 for total sam, 1 for map sam, 2 for unique sam, 3 for unmap sam[0]" << std::endl;
	std::cout << "\t-P          print sam file" << std::endl;
	std::cout << "\t-N          do RNA align\n" << std::endl;

	std::cout << "\tconfig : PARAMEERS" << std::endl;
	std::cout << "\t-F STR      input configure to get parameters[*]\n" << std::endl;

	std::cout << "Example :\n\tDirectAlignment build -f human.fa\n\tDirectAlignment align -f test.fq.gz -r human.fa\n\n";

	std::cout << "Version : " << PROGRAM_VERSION << std::endl;

	std::cout << "Contact : xuweibin<578760216@qq.com>\n\n";

}

void save(const std::string &file, PARAMETERS* par){
	tinyxml2::XMLDocument doc;
	tinyxml2::XMLDeclaration *decl = doc.NewDeclaration("xml version=\"1.0\" encoding=\"UTF-8\"");
	doc.LinkEndChild(decl);
	tinyxml2::XMLComment *com = doc.NewComment("DOCTYPE plist PUBLIC \" -//Apple//DTD PLIST 1.0//EN\" \"http://www.apple.com/DTDs/PropertyList-1.0.dtd\"");
	doc.LinkEndChild(com);

	tinyxml2::XMLElement* root = doc.NewElement("EXECUTE");
	root->SetAttribute("EXE", par->exepath.c_str());

	tinyxml2::XMLElement* newElement = doc.NewElement("DirectAlignment");
	newElement->SetAttribute("option", par->option.c_str());

	root->LinkEndChild(newElement);

	tinyxml2::XMLNode* t;
	char temp[255];

	t = doc.NewElement("ThreadNumber");
	sprintf(temp, "%d", par->numThreads);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("Memory");
	sprintf(temp, "%ld", par->mem);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("InputFile");
	t->LinkEndChild(doc.NewText(par->inputFile.c_str()));
	newElement->InsertEndChild(t);

	t = doc.NewElement("OutputPath");
	t->LinkEndChild(doc.NewText(par->outputPath.c_str()));
	newElement->InsertEndChild(t);

	t = doc.NewElement("Reference");
	t->LinkEndChild(doc.NewText(par->reference.c_str()));
	newElement->InsertEndChild(t);

	t = doc.NewElement("InDelRate");
	sprintf(temp, "%f", par->inDelRate);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("MismatchRate");
	sprintf(temp, "%f", par->mismatchRate);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("SeedLength");
	sprintf(temp, "%d", par->seed);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("MinLength");
	sprintf(temp, "%d", par->mlen);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("MapQuality");
	sprintf(temp, "%d", par->qualf);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("DNAorRNA");
	sprintf(temp, "%d", par->type);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("Clip");
	sprintf(temp, "%d", par->ifclip);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("OutputType");
	sprintf(temp, "%d", par->outputType);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	t = doc.NewElement("IsPrintSam");
	sprintf(temp, "%d", par->isprint);
	t->LinkEndChild(doc.NewText(temp));
	newElement->InsertEndChild(t);

	doc.InsertEndChild(root);

	//doc.Print();

	doc.SaveFile(file.c_str());
}//save xml config parameters

void load(std::string &file, PARAMETERS* par){
	tinyxml2::XMLDocument doc;
	doc.LoadFile(file.c_str());

	if (doc.ErrorID()){
		emessage("Load Configure Error", 1);
	}

	tinyxml2::XMLElement* t = doc.FirstChildElement("EXECUTE");
	par->exepath = t->FirstAttribute()->Value();

	t = t->FirstChildElement("DirectAlignment");
	par->option = t->FirstAttribute()->Value();


	//for (; studentElement != NULL; studentElement = studentElement->NextSiblingElement()) {
	//	TiXmlAttribute* attributeOfStudent = studentElement->FirstAttribute();  //获得student的name属性    
	//	for (; attributeOfStudent != NULL; attributeOfStudent = attributeOfStudent->Next()) {
	//		cout << attributeOfStudent->Name() << " : " << attributeOfStudent->Value() << std::endl;
	//	}
	//	TiXmlElement* studentContactElement = studentElement->FirstChildElement();//获得student的第一个联系方式   
	//	for (; studentContactElement != NULL; studentContactElement = studentContactElement->NextSiblingElement()) {
	//		string contactType = studentContactElement->Value();
	//		string contactValue = studentContactElement->GetText();
	//		cout << contactType << " : " << contactValue << std::endl;
	//	}
	//}

	t = t->FirstChildElement();
	for (; t != NULL; t = t->NextSiblingElement()) {
		std::string contactType = t->Value();
		std::string contactValue = "";
		const char * text = t->GetText();
		if (text)
			contactValue = text;
		if (contactType == "ThreadNumber"){
			par->numThreads = atoi(contactValue.c_str());
		}
		else if (contactType == "Memory"){
			par->mem = atol(contactValue.c_str());
		}
		else if (contactType == "InputFile"){
			par->inputFile = contactValue;
		}
		else if (contactType == "OutputPath"){
			par->outputPath = contactValue;
		}
		else if (contactType == "Reference"){
			par->reference = contactValue;
		}
		else if (contactType == "InDelRate"){
			par->inDelRate = atof(contactValue.c_str());
		}
		else if (contactType == "MismatchRate"){
			par->mismatchRate = atof(contactValue.c_str());
		}
		else if (contactType == "SeedLength"){
			par->seed = atoi(contactValue.c_str());
		}
		else if (contactType == "MinLength"){
			par->mlen = atoi(contactValue.c_str());
		}
		else if (contactType == "MapQuality"){
			par->qualf = atoi(contactValue.c_str());
		}
		else if (contactType == "DNAorRNA"){
			par->type = atoi(contactValue.c_str());
		}

		else if (contactType == "Clip"){
			par->ifclip = atoi(contactValue.c_str());
		}
		else if (contactType == "OutputType"){
			par->outputType = atoi(contactValue.c_str());
		}

		else if (contactType == "IsPrintSam"){
			par->isprint = atoi(contactValue.c_str());
		}
		else{
			wmessage((" unknown parameters : " + contactType).c_str());
		}
		//std::cout << contactType << " : " << contactValue << std::endl;
	}

}//parse xml config parameters

bool getopt(int argc, char ** argv, PARAMETERS *parameters){

	parameters->numThreads = get_CPU_core_num() - 2;
	if(parameters->numThreads <= 0) parameters->numThreads = 1;
	parameters->mem = 10000;//10000


#ifdef WIN32	
	pathAFile(_pgmptr, parameters->exepath, std::string(""));
#else
	char pgmptr[PATH_MAX];
	if(readlink("/proc/self/exe", pgmptr,sizeof(pgmptr)) <=0)  return -1;
	pathAFile(pgmptr, parameters->exepath, parameters->exefile);
#endif

	parameters->version = PROGRAM_VERSION;

	parameters->commendLine = "";

	parameters->reference = "";
	parameters->inputFile = "";
	parameters->outputPath = "";
	parameters->inputFiles.clear();
	parameters->option = "";
	


	parameters->isprint = false;///////////////////////
	parameters->type = true;//////////////////////////////


	parameters->ifclip = 1;/////////////////////////
	parameters->outputType = 0;/////////////////////////


	////////////////////////////////////////default init
	parameters->inDelRate = DFGP;
	parameters->mismatchRate = DFER;
	parameters->seed = 0;
	parameters->mlen = 0;
	parameters->qualf = UR;

	parameters->sm = false;
	parameters->sd = false;
	parameters->sc = false;
	/////////////////////////////////////////

	int nargc = 2;

	for (int i = 0; i < argc; i++){
		parameters->commendLine += argv[i];
		if (i < argc - 1)
			parameters->commendLine += "\t";
	}

	try{

		if (argc >= nargc)
		{
			parameters->option = argv[1];
		}
		else
		{
			Help(parameters);
			return false;
		}

		if (parameters->option == "build"){

			if (argc > nargc)
			{
				short i = nargc;
				while (*argv[i] == '-')
				{
					switch (*(argv[i] + 1))
					{

					case 'F':
					case 'f': i++; if (i >= argc){ throw "Address Exception"; } parameters->inputFile = argv[i];
						break;

					case 'S':
					case 's': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%d", &parameters->seed);
						break;

					default:
						break;
					}
					if (++i >= argc) break;
				}
			}
			if (parameters->inputFile.size() == 0){
				return false;
			}

		}
		else if (parameters->option == "align"){

			if (argc > nargc)
			{
				short i = nargc;
				while (*argv[i] == '-')
				{
					switch (*(argv[i] + 1))
					{
					case 'T':
					case 't': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%d", &parameters->numThreads);
						break;

					case 'F':
					case 'f': while (++i < argc && *argv[i] != '-'){ parameters->inputFiles.push_back(argv[i]); } i--;
						break;

					case 'R':
					case 'r': i++; if (i >= argc){ throw "Address Exception"; } parameters->reference = argv[i];
						break;

					case 'M':
					case 'm': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%f", &parameters->mismatchRate);
						break;

					case 'I':
					case 'i': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%f", &parameters->inDelRate);
						break;

					case 'S':
					case 's': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%d", &parameters->seed);
						break;

					case 'O':
					case 'o': i++; if (i >= argc){ throw "Address Exception"; } parameters->outputPath = argv[i];
						break;

					case 'L':
					case 'l': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%d", &parameters->mlen);
						break;

					case 'Q':
					case 'q': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%d", &parameters->qualf);
						break;

					case 'P':
					case 'p': parameters->isprint = true;
						break;

					case 'N':
					case 'n': parameters->type = false;
						break;

					case 'K':
					case 'k': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%d", &parameters->ifclip);
						break;

					case 'U':
					case 'u': i++; if (i >= argc){ throw "Address Exception"; } sscanf(argv[i], "%d", &parameters->outputType); 
						break;

					default:
						break;
					}
					if (++i >= argc) break;
				}
			}
			if (parameters->inputFiles.size() == 0 || parameters->reference.size() == 0){
				return false;
			}

		}
		else if (parameters->option == "config"){

			if (argc > nargc)
			{
				short i = nargc;
				while (*argv[i] == '-')
				{
					switch (*(argv[i] + 1))
					{

					case 'F':
					case 'f': i++; if (i >= argc){ throw "Address Exception"; } parameters->inputFile = argv[i];
						break;

					default:
						break;
					}
					if (++i >= argc) break;
				}
			}
			if (parameters->inputFile.size() == 0){
				return false;
			}

		}
		else{
			Help(parameters);
			return false;
		}

	}
	catch (...){ Help(parameters); emessage("PARSE PARAMETERS INCORRECT!", 4); return false; }

	
	if (parameters->option == "config"){
		load(parameters->inputFile, parameters);
		parameters->inputFiles.clear();
		parameters->inputFiles = split(parameters->inputFile, " ");
	}
	else{ 

		if (parameters->inputFiles.size() != 0 && parameters->inputFile.size() == 0){


			/*
			for (int i = 0; i < parameters->inputFiles.size(); i++){
				parameters->inputFile = parameters->inputFiles[i];  

				std::string tpath, tfile;
				pathAFile(parameters->inputFile, tpath, tfile);
				if (parameters->outputPath == ""){
					parameters->outputPath = tpath;
				}
				save(parameters->outputPath + FLSP + estring_replace(tfile, ".", "_config.xml"), parameters);

			}
			*/


			parameters->inputFile = "";
			for (int i = 0; i < parameters->inputFiles.size(); i++){ parameters->inputFile = parameters->inputFile + parameters->inputFiles[i] + " "; }

		}
		else if (parameters->inputFiles.size() == 0 && parameters->inputFile.size() != 0){

			save(estring_replace(parameters->inputFile, ".", "_config.xml"), parameters);
			parameters->inputFiles = split(parameters->inputFile, " ");

		}
		else{
			emessage("INPUT FILE NONE!", 4);
		}

	}
	

	std::string file, path;
	pathAFile(parameters->inputFiles[0], path, file);
	if (parameters->isprint)
		freopen((path + "\\alignmentLog.txt").c_str(), "w", stderr);//fclose(stderr);


	std::cerr << "PARAMETERS:\n";
	std::cerr << "#############################################################" << std::endl;
	std::cerr << "\tEXE Path       " << parameters->exepath << std::endl;
	std::cerr << "\tOption         " << parameters->option << std::endl;
	std::cerr << "\tThread Number  " << parameters->numThreads << std::endl;
	std::cerr << "\tMemory Set     " << parameters->mem << std::endl;
	std::cerr << "\tInput File     " << parameters->inputFile << std::endl;
	std::cerr << "\tOutput Path    " << parameters->outputPath << std::endl;
	std::cerr << "\tReference      " << parameters->reference << std::endl;
	std::cerr << "\tInDel Rate     " << parameters->inDelRate << std::endl;
	std::cerr << "\tMismatch Rate  " << parameters->mismatchRate << std::endl;
	std::cerr << "\tSeed Length    " << parameters->seed << std::endl;
	std::cerr << "\tMin Length     " << parameters->mlen << std::endl;
	std::cerr << "\tFilter Quality " << parameters->qualf << std::endl;
	std::cerr << "\tDNA or RNA     " << parameters->type << std::endl;
	std::cerr << "\tIf Clip        " << parameters->ifclip << std::endl;
	std::cerr << "\tOutput Type    " << parameters->outputType << std::endl;
	std::cerr << "\tIs Print Sam   " << parameters->isprint << std::endl;
	std::cerr << "#############################################################" << std::endl;
	

	return true;
}


void doInit(PARAMETERS &parameters){

	readFile rf(&parameters);
	writeFile wf(&parameters);

	tmulticast::parameters = &parameters;
	buildIndex::par = &parameters;

}

//*
int main(int argc, char* argv[])
{
	
	CountTime ct;
	ct.begin();


	static PARAMETERS parameters;


	if (!getopt(argc, argv, &parameters)){
		emessage("PARAMETERS NOT CORRECT", 4);
	}

	pmessage("DirectAlignment BEGIN");

	pmessage("Do Init");
	doInit(parameters);
	pmessage("Init Done");


	
	
	if (parameters.option == "align"){
		pmessage("Poccess Mapping...");
		
		pmessage("Loading Library...");
		static referenceGenomics refg;
		std::ifstream ifs;
		ifs.open(estring_replace(parameters.reference, ".", ".stat").c_str());
		if (ifs){
			while (!ifs.eof()){
				std::string line;
				std::getline(ifs, line);
				if (line.size() == 0) continue;
				std::vector<std::string> t = split(line, "\t");
				if (t[0] == "TOTAL"){
					refg.refToLen = atoll(t[1].c_str());
				}
			}
		}
		else{
			emessage("Please Build Index", 1);
		}
		ifs.close();
		refg.loadLibrary(parameters.reference, &parameters);		
		pmessage("Loading Library Done");


		tmulticast tmc;
		
		bool flag = false;
		
		for (int i = 0; i < parameters.inputFiles.size(); i++){

			parameters.inputFile = parameters.inputFiles[i];


			if (i == 0 && parameters.outputPath == ""){ flag = true; }

			std::string tpath, tfile;
			pathAFile(parameters.inputFile, tpath, tfile);
			if (flag){
				parameters.outputPath = tpath;
			}
			save(parameters.outputPath + "\\" + estring_replace(tfile, ".", "_config.xml"), &parameters);



			std::cout << "#####Pocessing : " << parameters.inputFile <<"#####"<< std::endl;
			tmc.process(refg);
			std::cout << "#####PocessDone : " << parameters.inputFile << "#####" << std::endl;
		}
		

		pmessage("Releasing Library...");
		refg.destrory(&parameters);
		pmessage("Releasing Library Done");


		wmessage("Not Completed");
	}
	else if (parameters.option == "build"){
		pmessage("Poccess building...");
		buildIndex bi;
		bi.stat();
		wmessage("Not Completed");
	}

	

	pmessage("Poccess Done");
	

	pmessage("DirectAlignment END");


	ct.end();
	//system("pause");
	return 0;
}
//*/


