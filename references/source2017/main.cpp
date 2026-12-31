/***************************************************************************************

 * The GeneticCode class, developed for
 * statistical test in Makukov & shCherbak (2017),
 * but might be used for a wider class of studies.
 *
 * Developed by Max Makukov <makukov@gmail.com>
 * License: Public Domain
 *

 ***************************************************************************************/


/* *************************************************************************************
 *
 *   This is an example of using the class GeneticCode
 *
 ***************************************************************************************/


#include <QVector>
#include <iostream>
#include "gencodegenerator.h"

using namespace std;


int main() {

    srand(107);


    // create the set of amino acids (in this case it is just the canonical set) + stop-codon
    // nc - side chain nucleon number
    // p - polar requirement, taken from Haig & Hurst (1991)

    QVector<AminoAcid> aa;
    aa.resize(21);

    aa[0].s = 'G'; aa[0].nc = 1; aa[0].p = 7.9;
    aa[1].s = 'A'; aa[1].nc = 15; aa[1].p = 7.0;
    aa[2].s = 'S'; aa[2].nc = 31; aa[2].p = 7.5;
    aa[3].s = 'P'; aa[3].nc = 41; aa[3].p = 6.6;
    aa[4].s = 'V'; aa[4].nc = 43; aa[4].p = 5.6;
    aa[5].s = 'T'; aa[5].nc = 45; aa[5].p = 6.6;
    aa[6].s = 'C'; aa[6].nc = 47; aa[6].p = 4.8;
    aa[7].s = 'L'; aa[7].nc = 57; aa[7].p = 4.9;
    aa[8].s = 'I'; aa[8].nc = 57; aa[8].p = 4.9;
    aa[9].s = 'N'; aa[9].nc = 58; aa[9].p = 10.0;
    aa[10].s = 'D'; aa[10].nc = 59; aa[10].p = 13.0;
    aa[11].s = 'Q'; aa[11].nc = 72; aa[11].p = 8.6;
    aa[12].s = 'K'; aa[12].nc = 72; aa[12].p = 10.1;
    aa[13].s = 'E'; aa[13].nc = 73; aa[13].p = 12.5;
    aa[14].s = 'M'; aa[14].nc = 75; aa[14].p = 5.3;
    aa[15].s = 'H'; aa[15].nc = 81; aa[15].p = 8.4;
    aa[16].s = 'F'; aa[16].nc = 91; aa[16].p = 5.0;
    aa[17].s = 'R'; aa[17].nc = 100; aa[17].p = 9.1;
    aa[18].s = 'Y'; aa[18].nc = 107; aa[18].p = 5.4;
    aa[19].s = 'W'; aa[19].nc = 130; aa[19].p = 5.2;
    aa[20].s = 'X'; aa[20].nc = 0; // stop-signal

    for (int i=0; i<20; ++i) aa[i].nb = 74; // standard block nucleon numbers

    aa[20].nb = 0;


    GeneticCode gc;
    gc.take_aa_list(aa.toList()); // import the set of amino acids to the GeneticCode class



    /*
     *
     * Example 1: reproducing the result similar to Freeland & Hurst (1997): The genetic code is one in a million
     *
     */

    gc.standard_code(); // generate the standard code

    cout << "Table of the standard code:" << endl << endl;

    gc.output(); // display the table of the standard code


    double standard_code_robustness = gc.error_cost();
    int robust_codes = 0;
    cout << "Searching codes more error-robust than the standard code..." << endl;
    for (int i=0; i<200000000; i++) {

        gc.create_block_structure(21, 0.9, 0.1);
        gc.populate_blocks();
        if ( gc.error_cost() <= standard_code_robustness ) robust_codes++;
        if (i%200000==0 && i>0) cerr << "... Found: " << robust_codes << " out of " << i << " generated codes" << endl;

    }


/*
 *
 *  Example 2: finding codes with codogram scores higher than that of the symmetrized standard code
 *
 */

/*
    gc.symmetrized_code(); // generate the symmetrized (euplotid) version of the standard code
    double score_standard = gc.get_score();

    gc.output();
    gc.output_codogram();


    int n_found = 0;

    for (int i=0; i<1000000; i++) {

        gc.create_block_structure(21, 0.9, 0.1);
        gc.populate_blocks();
        if ( gc.get_score() >= standard_score )
        {
            n_found++;
            gc.output();
            gc.output_codogram();
        }

        if (i%5000==0) cerr << "..." << i << "... Found: " << n_found << endl;

    }

*/

    return 0;

}
