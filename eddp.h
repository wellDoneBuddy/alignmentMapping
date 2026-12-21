#pragma once

#include <cstdlib>
#include <map>
#include <iostream>
#include <cstdio>
#include <vector>
#include <hash_map>
#include <stdint.h>
#include <limits.h>

//#include <boost/unordered_map.hpp> 
//#include <boost/sort/spreadsort/spreadsort.hpp>

#include "edlib.h"


typedef int HSPS;
typedef unsigned long long bitType; // for bit map




////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
typedef std::vector<bitType> bp_query_map;
typedef bitType bp_query_mask;
struct bp_query_struct{
	bp_query_map map;
	bp_query_mask mask;
	unsigned int length;
	int bf;
	int af;
	bool flag;
	bp_query_struct(){
		map.assign(4, 0);
	}
};
typedef bp_query_struct bp_query;
struct bp_match_struct{
	BSDTS rawpos;
	int score;
	BSDTS pos;
	bool fr;//forward | reverse
	int ids;
	int bgq;
	int bgt;
	int len;
	int strlen;
	int len2;
	bp_match_struct(){
		init();
	}
	void init(){
		score = 0;
		pos = 0;
		ids = -1;
		fr = true;
		bgq = -1;
		bgt = -1;
		len = -1;
		strlen = 0;
		rawpos = 0;	
		len2 = 0;
	}
	bool operator<(const bp_match_struct &k2)const
	{
		if (this->ids < k2.ids)
		{
			return true;
		}
		else if (this->ids > k2.ids){
			return false;
		}
		else{
			return this->pos < k2.pos;
		}
	}
};
typedef bp_match_struct bp_match;



/////////////////////////////////////////////////////////
class bpdp{
public:
	bpdp(){
		for (int i = 0; i < 256; i++){
			_nuc2int.push_back((char)i);
		}
		//in case the "caller" has already made this conversion
		_nuc2int[0] = (char)0;
		_nuc2int[1] = (char)1;
		_nuc2int[2] = (char)2;
		_nuc2int[3] = (char)3;
		_nuc2int[4] = (char)4;

		_nuc2int[(unsigned)'A'] = (char)0;
		_nuc2int[(unsigned)'a'] = (char)0;
		_nuc2int[(unsigned)'C'] = (char)1;
		_nuc2int[(unsigned)'c'] = (char)1;
		_nuc2int[(unsigned)'G'] = (char)2;
		_nuc2int[(unsigned)'g'] = (char)2;
		_nuc2int[(unsigned)'T'] = (char)3;
		_nuc2int[(unsigned)'t'] = (char)3;
		_nuc2int[(unsigned)'U'] = (char)3;
		_nuc2int[(unsigned)'u'] = (char)3;	
		_nuc2int[(unsigned)'N'] = (char)3;
		_nuc2int[(unsigned)'n'] = (char)3;

	}

	void build_query(const std::string& seq, bp_query &query, int len){
		query.length = (unsigned)len;
		query.mask = (bitType)1 << (query.length - 1);
		memset(&query.map[0], 0, sizeof(bitType)* query.map.size());
		for (unsigned i = 0; i < len; i++){
			query.map[(unsigned)_nuc2int[seq[i]]] |= (bitType)1 << i;
		}
	}

	bool global_local_scan_one(const bp_query& query, const char* ref_seq, int lent, int& mscore, int ms){

		int j, score;
		bitType Pv, Mv, Eq, Ph, Mh, Xv, Xh;
		bool flag = false;

		mscore = ms + CCP;
		score = query.length;	

		Pv = ((bitType)1 << query.length) - 1;

		Mv = 0;

		for (j = 0; j < lent; j++){

			Eq = query.map[_nuc2int[ref_seq[j]]];

			Xv = Eq | Mv;
			Xh = (((Xv & Pv) + Pv) ^ Pv) | Xv;
			Ph = Mv | ~(Xh | Pv);
			Mh = Pv & Xh;

			if ((Ph & query.mask))
				++score;
			else if ((Mh & query.mask))
				--score;

			Xv = (Ph << 1);
			Mv = Xh & Xv;

			Pv = (Mh << 1) | ~(Xv | Xh);

			//std::cout << j << " " << score << std::endl;

			if (score <= mscore){
				mscore = score;
				flag = true;
			}

		}

		return flag;
	}




	//////////////////////////////////////////////////////////////////////////////////////
	int build_query(const std::string& seq, bp_query &query, int pos, int seed, int len){

		int k, i, b;

		if (seed >= len) { query.flag = false; return -1; }
		query.flag = true;
		query.length = len - seed;
		query.mask = (bitType)1 << (query.length - 1);
		memset(&query.map[0], 0, sizeof(bitType)* query.map.size());

		k = 0;
		
		b = pos > query.length ? pos - query.length : 0;

		for (i = b; i < pos; i++){
			query.map[(unsigned)_nuc2int[seq[i]]] |= (bitType)1 << k++;
		}
		query.bf = k;
		for (i = pos + seed; k < query.length; i++){
			query.map[(unsigned)_nuc2int[seq[i]]] |= (bitType)1 << k++;
		}
		query.af = k - query.bf;
#ifdef DEBUG
		if(query.length != k){
			emessage("Build Query Not Equal", 5);
		}
#endif
		return b;
	}

	bool global_local_scan_one(const bp_query& query, const char* ref_seq, int lent, int pos, int seed, int& matchscore, int ms){

		int j, score, b, e;
		bool flag;
		bitType Pv, Mv, Eq, Ph, Mh, Xv, Xh;


		if (!query.flag){
			matchscore = 0;
			return true;
		}	

		for (j = 0; j < lent; j++){
			if (ref_seq[j] == 'N')
				return false;
		}

		flag = false;
		matchscore = ms;
		score = query.length;

		Pv = ((bitType)1 << query.length) - 1;

		Mv = 0;

		b = pos - query.bf - ms;
		b = b > 0 ? b : 0;
		e = pos + seed + ms + query.af;
		e = e < lent ? e : lent;

		for (j = b; j < pos; j++){

			Eq = query.map[(unsigned)_nuc2int[ref_seq[j]]];

			Xv = Eq | Mv;
			Xh = (((Xv & Pv) + Pv) ^ Pv) | Xv;
			Ph = Mv | ~(Xh | Pv);
			Mh = Pv & Xh;

			if ((Ph & query.mask) != 0)
				score += 1;
			else if ((Mh & query.mask) != 0)
				score -= 1;

			Xv = (Ph << 1);
			Mv = Xh & Xv;

			Pv = (Mh << 1) | ~(Xv | Xh);

			//std::cout << j << " " << score << std::endl;

			if (score <= matchscore){
				matchscore = score;
				flag = true;
			}

		}

		for (j = pos + seed; j < e; j++){

			Eq = query.map[(unsigned)_nuc2int[ref_seq[j]]];

			Xv = Eq | Mv;
			Xh = (((Xv & Pv) + Pv) ^ Pv) | Xv;
			Ph = Mv | ~(Xh | Pv);
			Mh = Pv & Xh;

			if ((Ph & query.mask) != 0)
				score += 1;
			else if ((Mh & query.mask) != 0)
				score -= 1;

			Xv = (Ph << 1);
			Mv = Xh & Xv;

			Pv = (Mh << 1) | ~(Xv | Xh);

			//std::cout << j << " " << score << std::endl;

			if (score <= matchscore){
				matchscore = score;
				flag = true;
			}

		}

		return flag;
	}





	////////////////////////////////////////////////////////////////////////////////////////////////////
	bool bitap_fuzzy_bitwise_search(const std::string &stext, const std::string &spattern, bp_match& match, int k)
	{
		if (k == 0){
			return bitap_bitwise_search(stext, spattern);
		}

		const char *text = stext.c_str();
		const char *pattern = spattern.c_str();

		int m = spattern.size();
		int i, d;

		if (pattern[0] == '\0') return false;
		//if (m > 31) return false;

		bool flag = false;

		/* Initialize the bit array R */
		for (i = 0; i <= k; ++i)
			R[i] = ~1;

		/* Initialize the pattern bitmasks */
		for (i = 0; i <= CHAR_MAX; ++i)
			pattern_mask[i] = ~0;
		for (i = 0; i < m; ++i)
			pattern_mask[pattern[i]] &= ~((bitType)1 << i);

		for (i = 0; text[i] != '\0'; ++i) {
			/* Update the bit arrays */
			bitType old_Rd1 = R[0];

			R[0] |= pattern_mask[text[i]];
			R[0] <<= 1;

			for (d = 1; d <= k; ++d) {
				bitType tmp = R[d];
				/* Substitution is all we care about */
				R[d] = (old_Rd1 & (R[d] | pattern_mask[text[i]])) << 1;

				old_Rd1 = tmp;

				if (0 == (R[k] & ((bitType)1 << m))) {
					flag = true;
					if (d < match.score){
						match.score = d;
					}
				}

			}

		}

		return flag;
	}

	bool bitap_bitwise_search(const std::string &stext, const std::string &spattern)
	{
		const char *text = stext.c_str();
		const char *pattern = spattern.c_str();

		int m = strlen(pattern);
		bitType RR;
		int i;	

		if (pattern[0] == '\0') return false;

		/* Initialize the bit array R */
		RR = ~1;

		/* Initialize the pattern bitmasks */
		for (i = 0; i <= CHAR_MAX; ++i)
			pattern_mask[i] = ~0;
		for (i = 0; i < m; ++i)
			pattern_mask[pattern[i]] &= ~((bitType)1 << i);

		for (i = 0; text[i] != '\0'; ++i) {
			/* Update the bit array */
			RR |= pattern_mask[text[i]];
			RR <<= 1;

			if (0 == (RR & ((bitType)1 << m)))
				return true;
		}

		return false;
	}


private:
	bitType R[1024];
	bitType pattern_mask[CHAR_MAX + 1];
	std::vector<char> _nuc2int;

};


////////////////////////////////////////////////////////////////////////////////////////////
#define	WLEN	  32	/* WORDT length */
#define	LOGWLEN	  5	/* log WORDT length -- round(LOG2(WLEN)) */
#define SMAX	  500	/* maximum string length -- multiple of WLEN */
#define BITMAX	  128	/* maximum bit string length -- round(SMAX/WLEN) */
#define	ALPHASIZE 4	/* alphabet size */

typedef unsigned int WORDT;
typedef short unsigned int INDEX;	/* i: alpha[i] == char */

const static WORDT bitmask[LOGWLEN] =
{ 0x55555555, 0x33333333, 0x0f0f0f0f, 0x00ff00ff, 0x0000ffff };

static void alphastrings(INDEX *s, int len, int &nWORDTs, WORDT a_strings[][BITMAX])
{

	register INDEX *p;
	register int i, j;

	for (i = 0; i < ALPHASIZE; i++)
	for (j = 0; j < nWORDTs; j++)
		a_strings[i][j] = 0;
	p = s;
	j = len;
	for (i = 0; i < j; i++)
		a_strings[*(p++)][i / WLEN] |= 1 << (i % WLEN);

	return;
}

static int bitcount(WORDT *wp, int &nWORDTs)
{
	register WORDT w, count;
	register int j, rshift, i;

	count = 0;
	for (i = 0; i < nWORDTs; i++) {
		w = *(wp++);
		rshift = 1;
		for (j = 0; j < LOGWLEN; j++) {
			w = (w & bitmask[j]) + ((w & ~bitmask[j]) >> rshift);
			rshift <<= 1;
		}
		count += w;
	}
	return (count);
}

static void bitops(WORDT *last, WORDT *cur, INDEX index, int &nWORDTs, WORDT a_strings[][BITMAX])
{
	register WORDT x, y;
	register int j;
	register WORDT *a_s;
	register WORDT top_borrow, bottombit;

	a_s = &a_strings[index][0];
	bottombit = 1;
	for (j = 0; j < nWORDTs; j++) {
		y = *(last++);
		x = y | *(a_s++);
		top_borrow = (y >> (WLEN - 1)) & 0x1;
		y = ((y << 1) | bottombit);
		if (x < y)
			top_borrow = 1;
		*(cur++) = x & ((x - y) ^ x);
		bottombit = top_borrow;
	}
	return;
}

static int bitlcs(std::string &a, int lena, std::string &b, int lenb)
{

	WORDT *pb1, *pb2, *t1;
	WORDT bit1[BITMAX];
	WORDT bit2[BITMAX];
	WORDT a_strings[ALPHASIZE][BITMAX];
	INDEX stringa[SMAX] = {};
	INDEX stringb[SMAX] = {};


	register int i;
	register INDEX *pbstring;


	for (i = 0; i < lena; i++){
		switch (a[i])
		{
		case 'A':
			stringa[i] = 0;
			break;
		case 'T':
		case 'U':
			stringa[i] = 1;
			break;
		case 'C':
			stringa[i] = 2;
			break;
		case 'G':
			stringa[i] = 3;
			break;
		}
	}

	for (i = 0; i < lenb; i++){
		switch (b[i])
		{
		case 'A':
			stringb[i] = 0;
			break;
		case 'T':
		case 'U':
			stringb[i] = 1;
			break;
		case 'C':
			stringb[i] = 2;
			break;
		case 'G':
			stringb[i] = 3;
			break;
		}
	}

	int nWORDTs = (lena + WLEN - 1) / WLEN;

	alphastrings(stringa, lena, nWORDTs, a_strings);
	/*** fprintf(stderr, "alphastrings done\n"); ***/

	pb1 = &bit1[0];
	for (i = 0; i < nWORDTs; i++)
		*pb1++ = 0;		/*** bit1[i] = 0; ***/
	pb1 = &bit1[0]; pb2 = &bit2[0];
	pbstring = stringb;

	for (i = 1; i <= lenb; i++) {
		bitops(pb1, pb2, *(pbstring++), nWORDTs, a_strings);
		/*** fprintf(stderr, "bitops done\n"); ***/

		t1 = pb1; pb1 = pb2; pb2 = t1;
	}
	return (bitcount(pb1, nWORDTs));
}

/* The bit-string LCS program, i.e the *.c and *.h files, in this subdirectory,
is released under the "GNU General Public License" (GPL) Version 2,
June 1991, [ http://www.gnu.org/copyleft/gpl.html ]  provided that
any resulting publications refer to the following paper:
L. Allison and T.I. Dix (1986).
A Bit-String Longest-Common-Subsequence Algorithm.
Inf. Proc.  Lett., V23, Dec' 1986, pp305-310.
- L. Allison & T. I. Dix, 5/2001
*/
/* NB. 1986 "classic" C, Vax 11-750,  no warranty! */


