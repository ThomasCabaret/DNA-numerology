/***************************************************************************************

 * The GeneticCode class, developed for
 * statistical test in Makukov & shCherbak (2017),
 * but might be used for a wider class of studies.
 *
 * Developed by Max Makukov <makukov@gmail.com>
 * License: Public Domain
 *

 ***************************************************************************************/



#ifndef GENETIC_CODE_GENERATOR
#define GENETIC_CODE_GENERATOR

#include <QString>
#include <QMap>
#include <QList>
#include <QVector>
#include <algorithm>
using namespace std;


typedef vector<char> Vc;
typedef vector<Vc> Vvc;

struct assisst {
    vector<int>::const_iterator begin;
    vector<int>::const_iterator end;
    vector<int>::const_iterator at;
};

typedef std::vector<int> Vi;
typedef std::vector<Vi> Vvi;
typedef std::vector<assisst> Vd;


// The structure representing amino acid
struct AminoAcid {
	char s; // one-letter designation
	double p; // polar requirement
	int nc; // side-chain nucleon number;
	int nb; // standard block nucleon number (74 for all except Stop)
};




// This class represents codon blocks - sets of codons with identical 1sr and 2nd bases,
// that encode a single entity (amino acid or stop-signal)
// A block may include from 1 to 4 codons
// This class is used in GeneticCode class below
class Block {
	public:
	Block() {}
	char b1() {
		switch (n1) {
			case 0: return 'T'; break;
			case 1: return 'C'; break;
			case 2: return 'A'; break;
			case 3: return 'G'; break;
			default: return '0'; break;
		}
	}
	char b2() {
		switch (n2) {
			case 0: return 'T'; break;
			case 1: return 'C'; break;
			case 2: return 'A'; break;
			case 3: return 'G'; break;
			default: return '0'; break;
		}
	}
	friend bool operator <=(const Block& B1, const Block& B2) {
		return ( B1.aa.nc <= B2.aa.nc);
	}
	friend bool operator <(const Block& B1, const Block& B2) {
		return ( B1.aa.nc < B2.aa.nc);
	}
	friend bool operator ==(const Block& B1, const Block& B2) {
		return ( B1.aa.nc == B2.aa.nc);
	}
	friend bool operator !=(const Block& B1, const Block& B2) {
		return ( B1.aa.nc != B2.aa.nc);
	}
	int n1;
	int n2;
	char b3;
	AminoAcid aa;
};


// The main class that represents a genetic code
class GeneticCode {

public:

    GeneticCode(); // class constructor

    void take_aa_list(QList<AminoAcid> aa_l);

    void create_block_structure(int N_blocks_min, double GC_param, double AT_param);
    // N_blocks_min is the mnimum number of blocks to be generated (should be 21, if all amino acids + stop-signal are to enter the code)
    // GC_param defines probability for strong boxes to be split
    // AT_param defines probability for weak boxes to stay unsplit

    void populate_blocks(); // populate blocks randomly
    void populate_blocks_stereochemically(); // populate blocks under the stereochemical hypothesis
    void populate_blocks_biosynthetically(); // populate blocks under the biosynthetic hypothesis

    double error_cost(bool mut_weight);
    // calculate error_cost of the code (using algorithm described in Novozhilov et al. (2009)
    // if mut_weight is false, no mutation weights are considered (transitions vs. transversions and codon positions are not biased)
    double error_cost(); // the same, with mut_weight = true by default


    void standard_code(); // generates the standard (canonical) version of the code
    void symmetrized_code(); // generates the euplotid version

    double get_score(); // calculate the score of the codogram according to the scheme described in Makukov & shCherbak (2017)

    void output();
    // outputs the table of the genetic code in plain text format
    // Uses one-letter designations for amino acids, arranged in a standard table,
    // where nucleotides go as T -> C -> A -> G,
    // from left to right, and from top to bottom

    void output_codogram();
    // outputs the genetic code in the form of a codogram, in text format
    // The upper part of a codogram (N-ending blocks) comes first, then comes the lower part
    // Nucleon numbers are shown vertically to match the columns
    // Also outputs the total score, and the symmetries detected (see decode_sym function for details)

    bool check_any_transformation();


private:

    bool is_box_strong(int, int);
    bool is_box_weak(int a, int b);
    double ambig_penalty(int qqq);
    int my_rand(int);
    void permutations(int start, int end); // tmp_str_list must be cleared before calling this function
    void swap(int iii, int jjj);
    char at_cg( char base );
    char ag_ct( char base ) ;
    char ac_tg( char base );
    bool both_R_or_Y(char c1, char c2);
    bool both_S_or_W(char c1, char c2);
    bool both_K_or_M(char c1, char c2);
    bool RY_inversion(char c1, char c2);
    bool SW_inversion(char c1, char c2);
    bool KM_inversion(char c1, char c2);
    void generate_ambig_combinations();
    double analyze_symmetries(Vc str);
    bool differ_in_one_position(Block b1, Block b2); //auxilliary function for biosynthetic model generation
    bool transversion(int ch1, int ch2);
    double mutation_weight(int i1, int j1, int i2, int j2);
    void generate_block_groups();
    void generate_codons();
    void generate_strings();
    AminoAcid get_random_aa();
    QString decode_sym(int);
    QString sym_word, sym_word_tmp1, sym_word_tmp2, sym_word_1, sym_word_2, sym_word_4, sym_word_5;

    int box[4][4];
    char aa_matrix[4][4];// for auxilliary purposes in generating genetic codes
    AminoAcid aa[4][4][4];
    QList<Block> blocks;
    QList<AminoAcid> aa_list;
    QList<AminoAcid> A;
    QList<Block> blks;
    QMap<char, AminoAcid> aa_map;
    int tmp, tmp2, n1, n2, am_leng;
    Block blk;
    int number_of_stop_codons;
    double cost_func;

    // these variables are for storing scores for various codogramm symmetries
    double score, max_score, min_score, mirror_score, total_score, str_score, min_score_global, max_score_global;
    double score_1, score_2, score_3_1, score_3_2, score_4, tmp_score, score_0;
    int ambig1, ambig2;
    int L, Leff, Nt, Na, Nc, Ng, Nr, Ny, Nw, Ns, Nk, Nm, uneven;
    int prev_L;
    bool symm;
    double shannon_weight;
    vector<Vvc> ambigs1, ambigs2;
    Vvc tmp_str_list;
    Vc tmp_str1, tmp_str2;
    Vvi ambig_combinations;
    double binary_weight_dir, binary_weight_inv, quaternary_weight_inv;
    bool transf1, transf2, transf3;
    double transformation_score;

    char temp_char;
    QList<Block> blocks_N;
    QList<Block> blocks_H;
    QList<Block> blocks_RY;
    QList<Block> blocks_G;
    Vc str1, str2, perm_str;
    Vvc all_str1, all_str2;

    Vvi ambig_numbers;
    Vi numbers;
    Vi ambigs_pos;
    Vi ambigs_leng;

    QVector<int> reg;
//  QVector<QString> symmetries;

    double shannon_weight_max_4;
    double shannon_weight_max_2;

};

#endif
