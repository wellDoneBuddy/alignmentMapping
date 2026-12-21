#ifndef EDLIB_H
#define EDLIB_H

#include <stdint.h>

#define BLOCKSZ 50
#define ARRAYS 400

/**
 * @file
 * @author Martin Sosic
 * @brief Main header file, containing all public functions and structures.
 */

#ifdef __cplusplus
extern "C" {
#endif

// Status codes
#define EDLIB_STATUS_OK 0
#define EDLIB_STATUS_ERROR 1

/**
 * Alignment methods - how should Edlib treat gaps before and after query?
 */
typedef enum {
    /**
     * Prefix method. Similar to global method, but with a small twist - gap at query end is not penalized.
     * What that means is that deleting elements from the end of second sequence is "free"!
     * For example, if we had "AACT" and "AACTGGC", edit distance would be 0, because removing "GGC" from the end
     * of second sequence is "free" and does not count into total edit distance. This method is appropriate
     * when you want to find out how well first sequence fits at the beginning of second sequence.
     */
    EDLIB_MODE_SHW,
    /**
     * Infix method. Similar as prefix method, but with one more twist - gaps at query end and start are
     * not penalized. What that means is that deleting elements from the start and end of second sequence is "free"!
     * For example, if we had ACT and CGACTGAC, edit distance would be 0, because removing CG from the start
     * and GAC from the end of second sequence is "free" and does not count into total edit distance.
     * This method is appropriate when you want to find out how well first sequence fits at any part of
     * second sequence.
     * For example, if your second sequence was a long text and your first sequence was a sentence from that text,
     * but slightly scrambled, you could use this method to discover how scrambled it is and where it fits in
     * that text. In bioinformatics, this method is appropriate for aligning read to a sequence.
     */
    EDLIB_MODE_HW
} EdlibAlignMode;

/**
 * Alignment tasks - what do you want Edlib to do?
 */
typedef enum {
	EDLIB_TASK_DISTANCE,  //!< Find edit distance and end locations.
	EDLIB_TASK_PATH       //!< Find edit distance, end locations and start locations and alignment path.
} EdlibAlignTask;


// Edit operations.
#define EDLIB_EDOP_MATCH 0    //!< Match.
#define EDLIB_EDOP_INSERT 1   //!< Insertion to target = deletion from query.
#define EDLIB_EDOP_DELETE 2   //!< Deletion from target = insertion to query.
#define EDLIB_EDOP_MISMATCH 3 //!< Mismatch.

typedef uint64_t Word;
static const int WORD_SIZE = sizeof(Word)* 8; // Size of Word in bits
static const Word WORD_1 = (Word)1;
static const Word HIGH_BIT_MASK = WORD_1 << (WORD_SIZE - 1);  // 100..00

// Data needed to find alignment.
struct AlignmentData {
	Word* Ps;
	Word* Ms;
	int* scores;
	int* firstBlocks;
	int* lastBlocks;

	AlignmentData(int maxNumBlocks, int targetLength) {
		// We build a complete table and mark first and last block for each column
		// (because algorithm is banded so only part of each columns is used).
		// TODO: do not build a whole table, but just enough blocks for each column.
		Ps = new Word[maxNumBlocks * targetLength];
		Ms = new Word[maxNumBlocks * targetLength];
		scores = new  int[maxNumBlocks * targetLength];
		firstBlocks = new int[targetLength];
		lastBlocks = new int[targetLength];
	}

	~AlignmentData() {
		delete[] Ps;
		delete[] Ms;
		delete[] scores;
		delete[] firstBlocks;
		delete[] lastBlocks;
	}
};

struct Block {
	Word P;  // Pvin
	Word M;  // Mvin
	int score; // score of last cell in block;

	Block() {}
	Block(Word P, Word M, int score) :P(P), M(M), score(score) {}
};

    /**
     * @brief Configuration object for edlibAlign() function.
     */
    typedef struct {
        /**
         * Set k to non-negative value to tell edlib that edit distance is not larger than k.
         * Smaller k can significantly improve speed of computation.
         * If edit distance is larger than k, edlib will set edit distance to -1.
         * Set k to negative value and edlib will internally auto-adjust k until score is found.
         */
        int k;

        /**
         * Alignment method.
         * EDLIB_MODE_NW: global (Needleman-Wunsch)
         * EDLIB_MODE_SHW: prefix. Gap after query is not penalized.
         * EDLIB_MODE_HW: infix. Gaps before and after query are not penalized.
         */
        EdlibAlignMode mode;

        /**
         * Alignment task - tells Edlib what to calculate. Less to calculate, faster it is.
         * EDLIB_TASK_DISTANCE - find edit distance and end locations of optimal alignment paths in target.
         * EDLIB_TASK_LOC - find edit distance and start and end locations of optimal alignment paths in target.
         * EDLIB_TASK_PATH - find edit distance, alignment path (and start and end locations of it in target).
         */
        EdlibAlignTask task;
    } EdlibAlignConfig;


    /**
     * Container for results of alignment done by edlibAlign() function.
     */
    typedef struct {
        /**
         * -1 if k is non-negative and edit distance is larger than k.
         */
        int editDistance;
        /**
         * Array of zero-based positions in target where optimal alignment paths end.
         * If gap after query is penalized, gap counts as part of query (NW), otherwise not.
         * Set to NULL if edit distance is larger than k.
         * If you do not free whole result object using edlibFreeAlignResult(), do not forget to use free().
         */
		int endLocations[ARRAYS];
        /**
         * Array of zero-based positions in target where optimal alignment paths start,
         * they correspond to endLocations.
         * If gap before query is penalized, gap counts as part of query (NW), otherwise not.
         * Set to NULL if not calculated or if edit distance is larger than k.
         * If you do not free whole result object using edlibFreeAlignResult(), do not forget to use free().
         */
		int startLocations[ARRAYS];

		int positionsSHW[ARRAYS];
        /**
         * Number of end (and start) locations.
         */
        int numLocations;
        /**
         * Alignment is found for first pair of start and end locations.
         * Set to NULL if not calculated.
         * Alignment is sequence of numbers: 0, 1, 2, 3.
         * 0 stands for match.
         * 1 stands for insertion to target.
         * 2 stands for insertion to query.
         * 3 stands for mismatch.
         * Alignment aligns query to target from begining of query till end of query.
         * If gaps are not penalized, they are not in alignment.
         * If you do not free whole result object using edlibFreeAlignResult(), do not forget to use free().
         */
		unsigned char alignment[ARRAYS];
        /**
         * Length of alignment.
         */
        int alignmentLength;
        /**
         * Number of different characters in query and target together.
         */
        int alphabetLength;

		AlignmentData * alignData;

		unsigned char query[ARRAYS];
		unsigned char target[ARRAYS];

		Word Peq[BLOCKSZ];

		Block block[BLOCKSZ];

		EdlibAlignConfig config;

    } EdlibAlignResult;

    /**
     * Frees memory in EdlibAlignResult that was allocated by edlib.
     * If you do not use it, make sure to free needed members manually using free().
     */
    void edlibFreeAlignResult(EdlibAlignResult& result);


    /**
     * Aligns two sequences (query and target) using edit distance (levenshtein distance).
     * Through config parameter, this function supports different alignment methods (global, prefix, infix),
     * as well as different modes of search (tasks).
     * It always returns edit distance and end locations of optimal alignment in target.
     * It optionally returns start locations of optimal alignment in target and alignment path,
     * if you choose appropriate tasks.
     * @param [in] query  First sequence.
     * @param [in] queryLength  Number of characters in first sequence.
     * @param [in] target  Second sequence.
     * @param [in] targetLength  Number of characters in second sequence.
     * @param [in] config  Additional alignment parameters, like alignment method and wanted results.
     * @return  Result of alignment, which can contain edit distance, start and end locations and alignment path.
     *          Make sure to clean up the object using edlibFreeAlignResult() or by manually freeing needed members.
     */
     void edlibAlign(const char* const query, int queryLength,
                                const char* const target, int targetLength,
								const EdlibAlignConfig& config, EdlibAlignResult& result);



#ifdef __cplusplus
}
#endif

#endif // EDLIB_H
