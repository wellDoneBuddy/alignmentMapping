#pragma once

#include "defh.h"









class IMyLock
{
public:
	virtual ~IMyLock() {}

	virtual void Lock() const = 0;
	virtual void Unlock() const = 0;
};


#ifdef WIN32

#include <windows.h>  

class Mutex : public IMyLock
{
public:
	Mutex(){
		m_mutex = ::CreateMutex(NULL, FALSE, NULL);
	}
	~Mutex(){
		::CloseHandle(m_mutex);
	}

	virtual void Lock() const{
		DWORD d = WaitForSingleObject(m_mutex, INFINITE);
	}
	virtual void Unlock() const{
		::ReleaseMutex(m_mutex);
	}

private:
	HANDLE m_mutex;
};

//Ëø  
class CLock
{
public:
	CLock(const IMyLock& m) : m_lock(m){
		m_lock.Lock();
	}
	~CLock(){
		m_lock.Unlock();
	}

private:
	const IMyLock& m_lock;
};


#else



#include <pthread.h>
 
//互斥锁类
class Mutex : public IMyLock
{
public:
	Mutex(){
		//pthread_mutex_init(&m_mutex, NULL);
		//pthread_cond_init(&cond, NULL);
		m_mutex = PTHREAD_MUTEX_INITIALIZER;
		cond = PTHREAD_COND_INITIALIZER;
	}
	~Mutex(){
		pthread_cond_destroy(&cond);
		pthread_mutex_destroy(&m_mutex);
	}
 
	virtual void Lock() const{
		//pthread_cond_wait(&cond, &m_mutex);
		pthread_mutex_lock(&m_mutex);
	}
	virtual void Unlock() const{
		//pthread_cond_signal(&cond);
		pthread_mutex_unlock(&m_mutex);
	}
 
private:
	pthread_mutex_t m_mutex;
	pthread_cond_t cond;
};
 
//锁
class CMyLock
{
public:
	CMyLock(const IMyLock&m) : m_lock(m)
	{
		m_lock.Lock();
	}
	~CMyLock(){
		m_lock.Unlock();
	}
 
private:
	const IMyLock& m_lock;
};

#endif












class writeFile
{
public:
	writeFile(PARAMETERS *parameters){
		this->parameters = parameters;
	}
	~writeFile(){
	
	}
	static void printHeader(const SAMP &samp);

public:
	static void writeLine(const std::vector<SAMHEAD> &lines);

public:
	static PARAMETERS *parameters;
	static std::ostream *out;
	static std::ofstream *out2;
	static FILE *fp;

public:
	//static boost::shared_mutex *fftmutex;
	static Mutex *tmutex;
	
};


