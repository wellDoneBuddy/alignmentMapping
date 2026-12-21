#pragma once

#include "defh.h"

#include "readFile.h"
#include "writeFile.h"
#include "referenceLB.h"


#include <stdlib.h>
#include <stack>



class tmulticast
{
public:
	tmulticast();
	~tmulticast();

public:
	void process(referenceGenomics&);

public:
	static PARAMETERS *parameters;
};

