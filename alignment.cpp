#include "alignment.h"




using namespace DirectGenomics;

alignment::alignment()
{

}


alignment::~alignment()
{

}

void alignment::splitRefMap(std::vector< std::vector<std::string> > *data, std::vector<SAMHEAD> *mpp, const PARAMETERS *par, referenceGenomics *regs, alndt &alndata){

	CountTime ctm, cthash, cted, ctrmd, ctdp;

	pmessage("Global and Local Alignment...");

	ctm.begin();


	mpp->assign(data->size(), SAMHEAD());
	alndata.numcn.assign(data->size(), LABV());





	bp_match t1;
	bpdp aln;
	bp_query qb;

	std::string tstr, tstrs, ttstr, ittstr;
	std::string ttstrs;
	std::string cut1s;
	std::string cut2s;
	std::string restr;
	std::string restrs;
	std::stringstream sso, ssomd, ssos;

	

	const char* const reference = regs->refgenomecis.c_str();
	BSDTS refTotalLen = regs->refgenomecis.size();

	int i, j, k;
	float maphit;
	int mlen, stlen, len, len2, readsz, bpst;
	int maxReduplecation, maxValidLenght;
	int ids;
	long long bb;
	BSDTS begin;
	int bgt;
	bool mflag;
	int rlen;
	int flen;
	bool bz;
	int clen1;
	int clen2;	
	int np;
	bool tamt;
	bool amt;
	int rpos;
	int refpos;
	int k1;
	int kpos;
	int xo, xm, xg;
	int numt, numt2;
	int tnum;
	int cnum, cxi;
	int cni;
	int cn;
	int nt;
	int strend;
	


	
	{

		for (i = 0; i < (*data).size(); i++){
			

			alndata.sh.init();
			alndata.sh.seqid = (*data)[i][0];
			tstr = (*data)[i][1]; 
			tstrs = (*data)[i][3].size() == 0 ? "*" : (*data)[i][3];
			alndata.sh.seqq = tstrs;
			alndata.sh.read = tstr;
			maphit = 0;

			try{

				if (tstr.size() != 0){

					mpp->at(i) = alndata.sh;

					if (tstr.size() >= par->mlen && tstr.find('N') == std::string::npos){

						mlen = tstr.size() > MAXLEN2 ? MAXLEN2 : tstr.size();

						buildIndex::reverseStr(tstr, par->type, ttstr);

						stlen = ttstr.size();
						len = myround(ttstr.size() * (par->mismatchRate + par->inDelRate + par->inDelRate)) + 1;
						len2 = tstr.size() + 2 * len;
						readsz = mlen * RMDPS;
						bpst = myround(mlen * (par->mismatchRate + par->inDelRate + par->inDelRate) * Erate);

						
						t1.init();


						cthash.begin();





						

						alndata.amatch.clear();
						alndata.list1.clear(), alndata.list2.clear();
						alndata.reduplecation1.clear(), alndata.reduplecation2.clear();
						alndata.validlen1.clear(), alndata.validlen2.clear();
						maxReduplecation = -1;
						maxValidLenght = -1;


						
						//with overlap + counter + filter, without overlap + kseed + filter



						buildIndex::seedMap2(tstr, par, alndata.list1);

						buildIndex::seedMap2(ttstr, par, alndata.list2);


						cthash.oneEnd();





#if WITHERROR == 0
						ctrmd.begin();


						sortMatch(alndata.list1);
						sortMatch(alndata.list2);



						removeAdjacentMatch(alndata.list1, alndata.reduplecation1, readsz, maxReduplecation, alndata.tvv, alndata.vtt);
						removeAdjacentMatch(alndata.list2, alndata.reduplecation2, readsz, maxReduplecation, alndata.tvv, alndata.vtt);
						removeInDup(alndata.list1, alndata.reduplecation1, maxReduplecation, alndata.vee);
						removeInDup(alndata.list2, alndata.reduplecation2, maxReduplecation, alndata.vee);




						ctrmd.oneEnd();




						ctdp.begin();
						aln.build_query(tstr, qb, mlen);
						for (j = 0; j < alndata.list1.size(); j++){
							ids = binarySearch(regs->chromlen, alndata.list1[j].first);
							if (ids >= 0){

								bb = (long long)(alndata.list1[j].first - regs->chromlen[ids]) - alndata.list1[j].second - len;
								begin = bb > 0 ? bb : 0;

								bgt = bb < 0 ? bb : 0;
								bgt = alndata.list1[j].second + len + bgt;


								strend = begin + regs->chromlen[ids] + len2 > refTotalLen ? refTotalLen - (begin + regs->chromlen[ids]) : len2;


								if (alndata.amatch.size() < CNMC && aln.global_local_scan_one(qb, reference + begin + regs->chromlen[ids], strend, t1.score, bpst)){
									
									t1.len2 = len2;

									//*
									t1.rawpos = alndata.list1[j].first;
									t1.pos = begin;
									t1.fr = true;
									t1.ids = ids;
									t1.bgq = alndata.list1[j].second;
									t1.bgt = bgt;
									alndata.amatch.push_back(t1);
									//*/
								}

							}
						}
						aln.build_query(ttstr, qb, mlen);
						for (j = 0; j < alndata.list2.size(); j++){
							ids = binarySearch(regs->chromlen, alndata.list2[j].first);
							if (ids >= 0){

								bb = (long long)(alndata.list2[j].first - regs->chromlen[ids]) - alndata.list2[j].second - len;
								begin = bb > 0 ? bb : 0;

								bgt = bb < 0 ? bb : 0;
								bgt = alndata.list2[j].second + len + bgt;

								strend = begin + regs->chromlen[ids] + len2 > refTotalLen ? refTotalLen - (begin + regs->chromlen[ids]) : len2;

								if (alndata.amatch.size() < CNMC && aln.global_local_scan_one(qb, reference + begin + regs->chromlen[ids], strend, t1.score, bpst)){

									t1.len2 = len2;

									//*
									t1.rawpos = alndata.list2[j].first;
									t1.pos = begin;
									t1.fr = false;
									t1.ids = ids;
									t1.bgq = alndata.list2[j].second;
									t1.bgt = bgt;
									alndata.amatch.push_back(t1);
									//*/
								}

							}
						}
						ctdp.oneEnd();

#endif



						removeLowMatch(alndata.amatch, alndata.numcn[i].num, CTC, alndata.rtt);



						



						///////////////////////////////////////////////////////////////////////////
						mflag = false;
						alndata.mpt.clear();
						alndata.mpst.clear();

						buildIndex::reverseStr(tstr, par->type, restr);
						restrs = tstrs;
						std::reverse(restrs.begin(), restrs.end());

						for (std::vector<bp_match>::iterator itt = alndata.amatch.begin(); itt != alndata.amatch.end(); itt++){



                            itt->len2 = (itt->pos + itt->len2 < regs->reflen[itt->ids] ? itt->len2 : regs->reflen[itt->ids] - itt->pos);
							mstrncpy(ittstr, reference + itt->pos + regs->chromlen[itt->ids], itt->len2);

							if (ittstr.find('N') != std::string::npos) continue;

							ttstr = tstr;
							ttstrs = tstrs;
							cut1s = "";
							cut2s = "";

							if (!itt->fr){ ttstr = restr; ttstrs = restrs; }


							alndata.mp.clear();
							alndata.mps.clear();


#if WITHERROR == 0
#ifdef DEBUG
							if (ttstr.substr(itt->bgq, par->seed) != (ittstr).substr(itt->bgt, par->seed)){
								std::cout << itt->bgq << " : " << ttstr << " - " << ttstr.substr(itt->bgq, par->seed) << std::endl;
								std::cout << itt->bgt << " : " << ittstr << " - " << (ittstr).substr(itt->bgt, par->seed) << std::endl;
								emessage("QueryTargetNotEqual", 5);
							}
#endif
#endif


							cted.begin();
							alndata.ser.init();
#if	MY == 1
							alndata.ser.qb = itt->bgq;
							alndata.ser.qe = itt->bgq + par->seed;
							alndata.ser.tb = itt->bgt;
							alndata.ser.te = itt->bgt + par->seed;
#endif
							EditDistance(ttstr, ittstr, alndata.mp, alndata.mps, &alndata.dpst, alndata.ser);
							cted.oneEnd();


							rlen = ttstr.length();

							flen = 0;

							/////////////////////////////////////////////////////////////////////////
							bz = false;
							if (par->ifclip == 0){

								flen = FLS(ttstr, alndata.mp, alndata.mps, par, alndata.ser, bz);

								clen1 = 0;
								clen2 = 0;
								DirectGenomics::trim(alndata.mp, alndata.mps, ttstr, clen1, clen2, alndata.ser.sum);

								for (k = 0; k < alndata.mp.size(); k++){
									alndata.mp[k].first = alndata.mp[k].first - clen1;
								}
								rlen = ttstr.length() - (clen1 + clen2);
								cut1s = ttstr.substr(0, clen1);
								cut2s = ttstr.substr(clen1 + rlen);
								ttstr = ttstr.substr(clen1, rlen);
								if (ttstrs != "*"){
									ttstrs = ttstrs.substr(clen1, rlen);
								}


#ifdef DEBUG
								if (flen != 0 && flen < rlen || rlen != ttstr.size()){
									emessage("len < rlen", 5);
								}
#endif

							}
							else{

								bz = (alndata.ser.sum < ttstr.size() * (par->mismatchRate + par->inDelRate + par->inDelRate)
									&& alndata.ser.summ < ttstr.size() * par->mismatchRate * ETHV && alndata.ser.sumd < ttstr.size() * par->inDelRate * GAPV && alndata.ser.sumi < ttstr.size() * par->inDelRate * GAPV);

							}


							rlen = rlen - alndata.ser.sum * EXP;//seem to map score

							//std::cout << alndata.ser.sum << std::endl;
							//for (int k = 0; k < mp.size(); k++){
							//std::cout << mp[k].first << "\t" << mp[k].second << "\t" << alndata.mps[k].first << "\t" << alndata.mps[k].second << std::endl;
							//}


#ifdef DEBUG
							int stum = 0;
							for (int k = 0; k < alndata.mp.size(); k++){
								stum += alndata.mps[k].first;
							}
							if (alndata.ser.sum != stum){
								emessage("SUM not equal", 2);
							}
							for (int k = 0; k < alndata.mp.size(); k++){
								if (alndata.mps[k].first != alndata.mps[k].second.size()){
									emessage("MPS not equal", 2);
								}
							}
							if (alndata.ser.sum < 0){
								emessage("SUM negative value", 2);
							}
#endif


							if (bz){

								maphit++;

#if CUTMIS == 0
								if ((alndata.ser.sumd * MISM1 + alndata.ser.sumi * MISM1 + alndata.ser.summ * GP1 < alndata.numcn[i].score) && ttstr.size() >= par->mlen){
#else
								if (((rlen == alndata.numcn[i].dlen && alndata.ser.sum < alndata.numcn[i].minscore) || rlen > alndata.numcn[i].dlen) && ttstr.size() >= par->mlen){
#endif						


									alndata.numcn[i].dlen = rlen;
									alndata.numcn[i].minscore = alndata.ser.sum;
									alndata.numcn[i].score = alndata.ser.sumd * MISM1 + alndata.ser.sumi * MISM1 + alndata.ser.summ * GP1;


									alndata.sh.pos2 = alndata.sh.pos;
									alndata.sh.mapq2 = alndata.sh.mapq;

									np = 0;
									tamt = false;
									while (true){
										amt = true;
										rpos = 0;
										refpos = np;
										while (true){
											for (k1 = 0; k1 < alndata.mp.size(); k1++){
												kpos = -1;
												if ((rpos + 1 == alndata.mp[k1].first && alndata.mp[k1].second != DELT) || (rpos == alndata.mp[k1].first && alndata.mp[k1].second == DELT)){
													kpos = k1;
												}
												if (kpos >= 0){
													if (alndata.mp[kpos].second == DELT){
														refpos += alndata.mps[kpos].first;
													}
													else if (alndata.mp[kpos].second == INST){
														rpos += alndata.mps[kpos].first;
													}
													else{
														refpos += alndata.mps[kpos].first;
														rpos += alndata.mps[kpos].first;
													}
												}
											}
											if (rpos >= ttstr.size())
												break;
											if (ittstr[refpos] != ttstr[rpos]) { amt = false; break; }
											refpos++;
											rpos++;
										}
										np++;
										if (amt){
											tamt = amt;
											break;
										}
									}
									begin = itt->pos + np;


									if (!tamt || begin == 0 || begin > regs->reflen[itt->ids]){
										emessage("POS ERROR", 2);
									}

									mflag = true;



									alndata.sh.reset();

									alndata.sh.score = alndata.ser.sum;
									alndata.sh.score2 = itt->score;


#if CUTMIS == 0
									alndata.sh.mapq = (1.0 * stlen / (alndata.numcn[i].score + PI / 2))  * rlen / par->seed;
#else
									alndata.sh.mapq = (1.0 * rlen / (alndata.ser.sum + PI / 2)) * rlen / par->seed;
#endif	


									alndata.sh.pos = begin;

									alndata.sh.chromname = regs->chromname[itt->ids];
									alndata.sh.read = ttstr;
									alndata.sh.seqq = ttstrs;

									alndata.sh.refs = ittstr;

									if (!itt->fr)
									{
										alndata.sh.flag = SAM_FSR;
									}
									else{
										alndata.sh.flag = SAM_FMD;
									}
									alndata.mpt = alndata.mp;
									alndata.mpst = alndata.mps;

									alndata.sh.cut1s = cut1s;
									alndata.sh.cut2s = cut2s;

								}

							}


						}



						if (mflag){

							//map quality = -10log10(Perr)/////////////////////////////////////////////////////////////////////////
							alndata.sh.mapq = int((1.0 / alndata.numcn[i].num) * alndata.sh.mapq + 1 - maphit);
							alndata.sh.mapq2 = int((1.0 / alndata.numcn[i].num) * alndata.sh.mapq2 + 1 - maphit);					


							alndata.sh.mapq = isNormalNumber(alndata.sh.mapq) && alndata.sh.mapq  > 0 ? alndata.sh.mapq : 0;
							alndata.sh.mapq2 = isNormalNumber(alndata.sh.mapq2) && alndata.sh.mapq2 > 0 ? alndata.sh.mapq2 : 0; 0;

					
							if (maphit == 1 && alndata.sh.mapq >= UR){
								alndata.sh.XT += "U";
							}
							else{
								alndata.sh.XT += "R";
							}


							xo = 0, xm = 0, xg = 0;
							numt = 1, numt2 = 1;

							tnum = 0;
							cnum = 0, cxi = 0;

							cni = 0;
							sso.str("");
							ssomd.str("");

							//CIGAR: M D I = X S H P/////////////////////////////////////////////////////////////

							for (cn = 0; cn < alndata.mpt.size(); cn++){

								if (alndata.mpt[cn].second != MIST){

									xg += alndata.mpst[cn].first;

									xo++;

									if (alndata.mpt[cn].second == INST){
										nt = alndata.mpt[cn].first - numt;

										if (nt > 0) { sso << nt << 'M'; tnum += nt; }

										numt = alndata.mpt[cn].first + alndata.mpst[cn].first;

										sso << alndata.mpst[cn].first << 'I';

										tnum += alndata.mpst[cn].first;


										if (cni == 0)
											cni = alndata.mpst[cn].first;
										else
											cni += alndata.mpst[cn].first;


									}
									else if (alndata.mpt[cn].second == DELT){
										nt = alndata.mpt[cn].first + 1 - numt;

										numt = alndata.mpt[cn].first + 1;

										if (nt > 0)  { sso << nt << 'M'; tnum += nt; }

										sso << alndata.mpst[cn].first << 'D';


										nt = alndata.mpt[cn].first + 1 - numt2;

										numt2 = alndata.mpt[cn].first + 1;

										ssomd << nt - cni << '^' << alndata.mpst[cn].second;

										cnum += nt - cni;

										cxi += cni;

										cni = 0;

									}


								}
								else{

									xm += alndata.mpst[cn].first;

									nt = alndata.mpt[cn].first - numt2;

									numt2 = alndata.mpt[cn].first + alndata.mpst[cn].first;

									ssomd << nt - cni << alndata.mpst[cn].second;

									cnum += nt - cni; cnum += alndata.mpst[cn].second.size();

									cxi += cni;

									cni = 0;

								}


							}

							nt = alndata.sh.read.size() + 1 - numt;
							if (nt > 0)  { sso << nt << 'M'; tnum += nt; }

							if (tnum != alndata.sh.read.length()){
								emessage("CIGAR ERROR", 2);
							}


							nt = alndata.sh.read.size() + 1 - numt2;
							ssomd << nt - cni;

							cnum += nt - cni;
							cxi += cni;
							if (cnum != alndata.sh.read.length() - cxi){
								emessage("MD ERROR", 2);
							}


							alndata.sh.cigar = sso.str();

							alndata.sh.MD += ssomd.str();

							if (alndata.sh.cigar.find('-') != std::string::npos || alndata.sh.MD.find('-') != std::string::npos){
								emessage("CIGAR OR MD ERROR(negative number)", 2);
							}

							
							ssos.str("");
							ssos<<xo;
							alndata.sh.XO += ssos.str();
							ssos.str("");
							ssos<<xg;
							alndata.sh.XG += ssos.str();
							ssos.str("");
							ssos<<xm;							
							alndata.sh.XM += ssos.str();
							ssos.str("");
							ssos<<(xm+xg);							
							alndata.sh.NM += ssos.str();

							if (alndata.sh.pos2 != 0){
       
							    ssos.str("");
							    ssos<<alndata.sh.pos2;	
								alndata.sh.XA += ssos.str();
								ssos.str("");
							    ssos<<alndata.sh.mapq2;	
								alndata.sh.XS += ssos.str();
								
							}

							if (alndata.sh.cut1s.size() != 0){
								ssos.str("");
							    ssos<<alndata.sh.cut1s.size();	                                                        
								alndata.sh.DG += ssos.str();
							}

							mpp->at(i) = alndata.sh;
							//*pointer, use memcpy()

						}
						else{

							mpp->at(i) = alndata.sh;
							//*pointer, use memcpy()

						}


					}

				}
				else{
					break;
				}

			}
			catch (.../*std::bad_alloc*/){ emessage("Bad Exception", 3); return; }

		}

		
	}


	cthash.print("Hash");
	ctrmd.print("RD");
	ctdp.print("DP");
	cted.print("ED");
	ctm.end();


}
