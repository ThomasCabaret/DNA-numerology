/***************************************************************************************

 * The GeneticCode class, developed for
 * statistical test in Makukov & shCherbak (2017),
 * but might be used for a wider class of studies.
 *
 * Developed by Max Makukov <makukov@gmail.com>
 * License: Public Domain
 *

 ***************************************************************************************/



#include "gencodegenerator.h"
#include <cmath>
#include <iostream>
#include <random>

using namespace std;

mt19937 rng(rand());
uniform_real_distribution<> uniform_distr(0, 1);


int GeneticCode::my_rand(int a){ // generate a random integer between 0 and a (including 0, and excluding a)
    int res = ceil(  a*(uniform_distr(rng))) - 1;
     if ( res == a  ) res = a-1;
     if ( res < 0 ) res = 0;
    return res;
}



void GeneticCode::take_aa_list(QList<AminoAcid> aa_l) {

    aa_list = aa_l;
    return;
}


void GeneticCode::create_block_structure(int N_blocks_min, double GC_param, double AT_param) {

    while (true) {

        blocks.clear();
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {

                blk.n1 = i;
                blk.n2 = j;
                if (is_box_strong(i, j)) {
                    if (my_rand(160) > int(round(160 * GC_param) )) {
                        //cout << tmp << "   " << round(160*GC_param) << endl;
                        blk.b3 = 'N';
                        blocks.push_back(blk);
                        box[i][j] = 0;
                    }
                    else if ( my_rand(12) > 0 ) {
                        blk.b3 = 'Y';
                        blocks.push_back(blk);
                        blk.b3 = 'R';
                        blocks.push_back(blk);
                        box[i][j] = 1;
                    }
                    else {
                        blk.b3 = 'H';
                        blocks.push_back(blk);
                        blk.b3 = 'G';
                        blocks.push_back(blk);
                        box[i][j] = 2;
                    }
                    continue;
                }

                if (is_box_weak(i, j)) {

                    if (my_rand(160) > int(round(160 * AT_param)) ) {

                        if ( my_rand(12) > 1 ) {
                            blk.b3 = 'Y';
                            blocks.push_back(blk);
                            blk.b3 = 'R';
                            blocks.push_back(blk);
                            box[i][j] = 1;
                        }
                        else {
                            blk.b3 = 'H';
                            blocks.push_back(blk);
                            blk.b3 = 'G';
                            blocks.push_back(blk);
                            box[i][j] = 2;
                        }
                    }
                    else {
                        blk.b3 = 'N';
                        blocks.push_back(blk);
                        box[i][j] = 0;
                    }

                    continue;
                }

                // mixed box

                tmp = my_rand(160);
                if (tmp > 80 ) {
                    blk.b3 = 'N';
                    blocks.push_back(blk);
                    box[i][j] = 0;
                }
                else if ( tmp > 6 ) {
                    blk.b3 = 'Y';
                    blocks.push_back(blk);
                    blk.b3 = 'R';
                    blocks.push_back(blk);
                    box[i][j] = 1;
                }
                else {
                    blk.b3 = 'H';
                    blocks.push_back(blk);
                    blk.b3 = 'G';
                    blocks.push_back(blk);
                    box[i][j] = 2;
                }

            }

        if (blocks.size() >= N_blocks_min) break;

    }
    return;
}




bool GeneticCode::is_box_strong(int a, int b) {

	if (( a==1 || a==3) && (b==1 || b==3)) return true;
	return false;
}


bool GeneticCode::is_box_weak(int a, int b) {

	if (( a==0 || a==2) && (b==0 || b==2)) return true;
	return false;
}






void GeneticCode::populate_blocks() {

    A = aa_list;
    blks = blocks;
    blocks.clear();

    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            aa_matrix[i][j] = '0';

    // filling randomly 21 blocks with 20 distinct amino acids and stop-signal
    while (A.size() > 0)
    {
        tmp = my_rand(A.size());
        tmp2 = my_rand(blks.size());
        blks[tmp2].aa = A[tmp];
        aa_matrix[blks[tmp2].n1][blks[tmp2].n2] = A[tmp].s;
        blocks.push_back(blks[tmp2]);
        A.removeAt(tmp);
        blks.removeAt(tmp2);
    }

    // populate the remaining blocks with random amino acids
    // besides, for split boxes check that amino acids should not be the same to prevent counting an unsplit box as two split boxes coding the same aa
    for (int k = 0; k < blks.size(); ++k) {
        if (blks[k].b3 == 'N') {
            tmp = my_rand(aa_list.size());
            blks[k].aa = aa_list[tmp];
            blocks.push_back(blks[k]);
        }
        else {
            while (true) {
                tmp = my_rand(aa_list.size());
                if (aa_list[tmp].s != aa_matrix[blks[k].n1][blks[k].n2]) break;
            }
            blks[k].aa = aa_list[tmp];
            blocks.push_back(blks[k]);
        }
    }

    generate_block_groups();
}






void GeneticCode::populate_blocks_stereochemically() {

    aa_map.clear();
    for (int i = 0; i < aa_list.size(); ++i)
        aa_map.insert(aa_list[i].s, aa_list[i]);

    blks = blocks;
    blocks.clear();

    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            aa_matrix[i][j] = '0';

    if (my_rand(100) < 99) { // binding Arg to CGN, CGY, CGR, or CAH with probability 0.99

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 1 && blks[k].n2 == 3) {
                if (blks[k].b3 == 'G') continue;
                else {
                    blks[k].aa = aa_list[17];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[1][3] = 'R';
                    aa_map.remove('R');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 99) { // binding Arg to AGR, AGN or AGG with probability 0.99

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 2 && blks[k].n2 == 3) {
                if (blks[k].b3 == 'Y' || blks[k].b3 == 'H') continue;
                else {
                    blks[k].aa = aa_list[17];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[2][3] = 'R';
                    aa_map.remove('R');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 98) { // binding Trp to TGG, TGR or TGN with probability 0.98

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 0 && blks[k].n2 == 3) {
                if (blks[k].b3 == 'Y' || blks[k].b3 == 'H') continue;
                else {
                    blks[k].aa = aa_list[19];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[0][3] = 'W';
                    aa_map.remove('W');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 90) { // binding His to CAN, CAY or CAH with probability 0.9

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 1 && blks[k].n2 == 2) {
                if (blks[k].b3 == 'R' || blks[k].b3 == 'G') continue;
                else {
                    blks[k].aa = aa_list[15];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[1][2] = 'H';
                    aa_map.remove('H');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 88) { // binding Tyr to TAN, TAY or TAH with probability 0.88

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 0 && blks[k].n2 == 2) {
                if (blks[k].b3 == 'R' || blks[k].b3 == 'G') continue;
                else {
                    blks[k].aa = aa_list[18];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[0][2] = 'Y';
                    aa_map.remove('Y');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 86) { // binding Phe to TTN, TTY or TTH with probability 0.86

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 0 && blks[k].n2 == 0) {
                if (blks[k].b3 == 'R' || blks[k].b3 == 'G') continue;
                else {
                    blks[k].aa = aa_list[16];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[0][0] = 'F';
                    aa_map.remove('F');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 77) { // binding Ile to ATN, ATY or ATH with probability 0.77

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 2 && blks[k].n2 == 0) {
                if (blks[k].b3 == 'R' || blks[k].b3 == 'G') continue;
                else {
                    blks[k].aa = aa_list[8];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[2][0] = 'I';
                    aa_map.remove('I');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 75) { // binding Leu to CTN, CTY or CTH with probability 0.75

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 1 && blks[k].n2 == 0) {
                if (blks[k].b3 == 'R' || blks[k].b3 == 'G') continue;
                else {
                    blks[k].aa = aa_list[7];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[1][0] = 'L';
                    aa_map.remove('L');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 66) { // binding Val to GTN, GTY, GTR or GTH with probability 0.66

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 3 && blks[k].n2 == 0) {
                if (blks[k].b3 == 'R' || blks[k].b3 == 'G') continue;
                else {
                    blks[k].aa = aa_list[4];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[3][0] = 'V';
                    aa_map.remove('V');
                    break;
                }
            }
        }
    }

    if (my_rand(100) < 64) { // binding Gln to CAN, CAR, or CGG with probability 0.64

        for (int k = 0; k < blks.size(); ++k) {
            if ( blks[k].n1 == 1 && blks[k].n2 == 2) {
                if (blks[k].b3 == 'Y' || blks[k].b3 == 'H') continue;
                else {
                    blks[k].aa = aa_list[11];
                    blocks.push_back(blks[k]);
                    blks.removeAt(k);
                    aa_matrix[1][2] = 'Q';
                    aa_map.remove('Q');
                    break;
                }
            }
        }
    }

    A = aa_map.values();

    AminoAcid tmp_aa;
    while (blks.size() > 0) {

        tmp2 = my_rand(blks.size());

        if (A.size() == 0)
            tmp_aa = get_random_aa();
        else {
            tmp = my_rand(A.size());
            tmp_aa = A[tmp];
            A.removeAt(tmp);
        }
        blks[tmp2].aa = tmp_aa;
        aa_matrix[blks[tmp2].n1][blks[tmp2].n2] = tmp_aa.s;
        blocks.push_back(blks[tmp2]);
        blks.removeAt(tmp2);
    }

    // populate the remaining blocks with random amino acids
    // besides, for split boxes check that amino acids should not be the same to prevent counting an unsplit box as two split boxes coding the same aa
    for (int k = 0; k < blks.size(); ++k) {
        if (blks[k].b3 == 'N') {
            tmp = my_rand(aa_list.size());
            blks[k].aa = aa_list[tmp];
            blocks.push_back(blks[k]);
        }
        else {
            while (true) {
                tmp = my_rand(aa_list.size());
                if (aa_list[tmp].s != aa_matrix[blks[k].n1][blks[k].n2]) break;
            }
            blks[k].aa = aa_list[tmp];
            blocks.push_back(blks[k]);
        }
    }

    generate_block_groups();

}





AminoAcid GeneticCode::get_random_aa() {

    int tmp = my_rand(aa_list.size());
    return aa_list[tmp];
}







void GeneticCode::populate_blocks_biosynthetically() {

    aa_map.clear();
    for (int i = 0; i < aa_list.size(); ++i)
        aa_map.insert(aa_list[i].s, aa_list[i]);

    blks = blocks;
    random_shuffle(blks.begin(), blks.end() );
    blocks.clear();

    // begin with Asp

    tmp = my_rand(blks.size());
    blk = blks[tmp];
    blk.aa = aa_list[10];
    blocks.push_back(blk);
    aa_map.remove('D');
    blks.removeAt(tmp);
    for (int k = 0; k < blks.size(); ++k) { // assgin Asn so that it differs from Asp only by one base change
        if ( differ_in_one_position(blks[k], blk)) {
            blks[k].aa = aa_list[9];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('N');
            break;
        }
    }
    for (int k = 0; k < blks.size(); ++k) { // assgin Lys so that it differs from Asp only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[12];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('K');
            break;
        }
    }
    for (int k = 0; k < blks.size(); ++k) { // assgin Thr so that it differs from Asp only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blk = blks[k];
            blk.aa = aa_list[5];
            blocks.push_back(blk);
            blks.removeAt(k);
            aa_map.remove('T');
            break;
        }
    }

    for (int k = 0; k < blks.size(); ++k) { // assgin Ile so that it differs from Thr (which is now stored in blk) only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[8];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('I');
            break;
        }
    }

    for (int k = 0; k < blks.size(); ++k) { // assgin Met so that it differs from Thr (which is now stored in blk) only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[14];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('M');
            break;
        }
    }

    // assign Glu randomly
    tmp = my_rand(blks.size());
    blk = blks[tmp];
    blk.aa = aa_list[13];
    blocks.push_back(blk);
    aa_map.remove('E');
    blks.removeAt(tmp);

    for (int k = 0; k < blks.size(); ++k) { // assgin Arg so that it differs from Glu only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[17];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('R');
            break;
        }
    }

    for (int k = 0; k < blks.size(); ++k) { // assgin Pro so that it differs from Glu only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[3];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('P');
            break;
        }
    }

    for (int k = 0; k < blks.size(); ++k) { // assgin Gln so that it differs from Glu only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blk = blks[k];
            blk.aa = aa_list[11];
            blocks.push_back(blk);
            blks.removeAt(k);
            aa_map.remove('Q');
            break;
        }
    }

    for (int k = 0; k < blks.size(); ++k) { // assgin His so that it differs from Gln (now in blk) only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[15];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('H');
            break;
        }
    }

    // assign Ser randomly
    tmp = my_rand(blks.size());
    blk = blks[tmp];
    blk.aa = aa_list[2];
    blocks.push_back(blk);
    aa_map.remove('S');
    blks.removeAt(tmp);

    for (int k = 0; k < blks.size(); ++k) { // assgin Trp so that it differs from Ser only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[19];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('W');
            break;
        }
    }

    for (int k = 0; k < blks.size(); ++k) { // assgin Cys so that it differs from Ser only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[6];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('C');
            break;
        }
    }

    // assign Phe randomly
    tmp = my_rand(blks.size());
    blk = blks[tmp];
    blk.aa = aa_list[16];
    blocks.push_back(blk);
    aa_map.remove('F');
    blks.removeAt(tmp);

    for (int k = 0; k < blks.size(); ++k) { // assgin Tyr so that it differs from Phe only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[18];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('Y');
            break;
        }
    }

    // assign Val randomly
    tmp = my_rand(blks.size());
    blk = blks[tmp];
    blk.aa = aa_list[4];
    blocks.push_back(blk);
    aa_map.remove('V');
    blks.removeAt(tmp);

    for (int k = 0; k < blks.size(); ++k) { // assgin Tyr so that it differs from Phe only by one base change
        if ( differ_in_one_position(blks[k], blk) ) {
            blks[k].aa = aa_list[7];
            blocks.push_back(blks[k]);
            blks.removeAt(k);
            aa_map.remove('L');
            break;
        }
    }

    A = aa_map.values();

    while (A.size() > 0) {
        tmp = my_rand(A.size());
        tmp2 = my_rand(blks.size());
        blks[tmp2].aa = A[tmp];
        aa_matrix[blks[tmp2].n1][blks[tmp2].n2] = A[tmp].s;
        blocks.push_back(blks[tmp2]);
        A.removeAt(tmp);
        blks.removeAt(tmp2);
    }


    // populate the remaining blocks with random amino acids
    // besides, for split boxes check that amino acids should not be the same to prevent counting an unsplit box as two split boxes coding the same aa
    for (int k = 0; k < blks.size(); ++k) {
        if (blks[k].b3 == 'N') {
            tmp = my_rand(aa_list.size());
            blks[k].aa = aa_list[tmp];
            blocks.push_back(blks[k]);
        }
        else {
            while (true) {
                tmp = my_rand(aa_list.size());
                if (aa_list[tmp].s != aa_matrix[blks[k].n1][blks[k].n2]) break;
            }
            blks[k].aa = aa_list[tmp];
            blocks.push_back(blks[k]);
        }
    }

    generate_block_groups();

}





void GeneticCode::generate_block_groups() {

    blocks_N.clear();
    blocks_H.clear();
    blocks_RY.clear();
    blocks_G.clear();

    for (int k = 0; k < blocks.size(); ++k) {
        if ( blocks[k].b3 == 'N' ) blocks_N.push_back(blocks[k]);
        if ( blocks[k].b3 == 'H' ) blocks_H.push_back(blocks[k]);
        if ( blocks[k].b3 == 'R' || blocks[k].b3 == 'Y' ) blocks_RY.push_back(blocks[k]);
        if ( blocks[k].b3 == 'G' ) blocks_G.push_back(blocks[k]);
        if ( blocks[k].b3 == 'A' ) blocks_G.push_back(blocks[k]);
    }
}








void GeneticCode::generate_codons() {

    for (int k = 0; k < blocks.size(); ++k) {
        n1 = blocks[k].n1;
        n2 = blocks[k].n2;

        switch (blocks[k].b3) {
            case 'N':
                for (int z = 0; z < 4; ++z)
                    aa[n1][n2][z] = blocks[k].aa;
                break;

            case 'H':
                for (int z = 0; z < 3; ++z)
                    aa[n1][n2][z] = blocks[k].aa;
                break;

            case 'Y':
                for (int z = 0; z < 2; ++z)
                    aa[n1][n2][z] = blocks[k].aa;
                break;

            case 'R':
                for (int z = 2; z < 4; ++z)
                    aa[n1][n2][z] = blocks[k].aa;
                break;

            case 'G':
                aa[n1][n2][3] = blocks[k].aa;
                break;

            case 'A':
                aa[n1][n2][2] = blocks[k].aa;
                break;
        }
    }

    number_of_stop_codons = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 4; ++k)
                if ( aa[i][j][k].s == 'X' ) number_of_stop_codons++;

}






void GeneticCode::output() {

    generate_codons();
    for (int i = 0; i < 4; ++i) {

        for (int j = 0; j < 4; ++j) {

            for (int k = 0; k < 4; ++k)
                cout << aa[i][j][k].s;
            cout << "  ";
        }
        cout << endl << endl;
    }
    cout << endl;
}





double GeneticCode::error_cost() {
    return error_cost(true);
}





double GeneticCode::error_cost(bool consider_mutation_weights) {

    generate_codons();

    cost_func = 0.0;

    for ( int i = 0; i < 4; ++i )
        for ( int j = 0; j < 4; ++j) {

            for ( int k = 0; k < 4; ++k )
                for ( int k1 = k + 1; k1 < 4; ++k1)
                    if (aa[i][j][k].nc != 0 && aa[i][j][k1].nc != 0 ) {
                        cost_func += fabs( aa[i][j][k].p - aa[i][j][k1].p ); // changes in third positions are within the same group
                    }

            for ( int i1 = i + 1; i1 < 4; ++i1 )
                for ( int k = 0; k < 4; ++k )
                    if ( aa[i][j][k].nc != 0 && aa[i1][j][k].nc != 0 ) {
                        cost_func += (consider_mutation_weights ? mutation_weight(i, j, i1, j) : 1.0) * fabs( aa[i][j][k].p - aa[i1][j][k].p );
                    }

            for ( int j1 = j + 1; j1 < 4; ++j1)
                for ( int k = 0; k < 4; ++k )
                    if ( aa[i][j][k].nc != 0 && aa[i][j1][k].nc != 0 ) {
                        cost_func += (consider_mutation_weights ? mutation_weight(i, j, i, j1) : 1.0) * fabs( aa[i][j][k].p - aa[i][j1][k].p );
                    }
        }

    return cost_func / double(64 - number_of_stop_codons);

}





bool GeneticCode::transversion(int ch1, int ch2) {

    if (  (ch1 == 0 || ch1 == 1) && (ch2 == 2 || ch2 == 3) ) return true;
    if (  (ch1 == 2 || ch1 == 3) && (ch2 == 0 || ch2 == 1) ) return true;
    return false;
}





double GeneticCode::mutation_weight(int i1, int j1, int i2, int j2) {

    if ( (i1 == i2) && (j1 == j2) ) return 0.0;
    if ( i1 != i2 ) {
        if ( transversion(i1, i2 ) ) return 0.5;
        else return 1.0;
    }
    if ( j1 != j2 ) {
        if ( transversion(j1, j2 ) ) return 0.1;
        else return 0.5;
    }
    return 1.0;
}





void GeneticCode::symmetrized_code() {

    blocks.clear();
    blk.n1 = 0; blk.n2 = 0; blk.b3 = 'Y'; blk.aa = aa_list[16]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 0; blk.b3 = 'R'; blk.aa = aa_list[7]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[2]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[18]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[20]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 3; blk.b3 = 'H'; blk.aa = aa_list[6]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 3; blk.b3 = 'G'; blk.aa = aa_list[19]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 0; blk.b3 = 'N'; blk.aa = aa_list[7]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[3]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[15]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[11]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 3; blk.b3 = 'N'; blk.aa = aa_list[17]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 0; blk.b3 = 'H'; blk.aa = aa_list[8]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 0; blk.b3 = 'G'; blk.aa = aa_list[14]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[5]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[9]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[12]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 3; blk.b3 = 'Y'; blk.aa = aa_list[2]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 3; blk.b3 = 'R'; blk.aa = aa_list[17]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 0; blk.b3 = 'N'; blk.aa = aa_list[4]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[1]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[10]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[13]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 3; blk.b3 = 'N'; blk.aa = aa_list[0]; blocks.push_back(blk);

    generate_block_groups();

    return;
}





void GeneticCode::standard_code() {

    blocks.clear();
    blk.n1 = 0; blk.n2 = 0; blk.b3 = 'Y'; blk.aa = aa_list[16]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 0; blk.b3 = 'R'; blk.aa = aa_list[7]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[2]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[18]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[20]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 3; blk.b3 = 'Y'; blk.aa = aa_list[6]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 3; blk.b3 = 'A'; blk.aa = aa_list[20]; blocks.push_back(blk);
    blk.n1 = 0; blk.n2 = 3; blk.b3 = 'G'; blk.aa = aa_list[19]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 0; blk.b3 = 'N'; blk.aa = aa_list[7]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[3]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[15]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[11]; blocks.push_back(blk);
    blk.n1 = 1; blk.n2 = 3; blk.b3 = 'N'; blk.aa = aa_list[17]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 0; blk.b3 = 'H'; blk.aa = aa_list[8]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 0; blk.b3 = 'G'; blk.aa = aa_list[14]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[5]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[9]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[12]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 3; blk.b3 = 'Y'; blk.aa = aa_list[2]; blocks.push_back(blk);
    blk.n1 = 2; blk.n2 = 3; blk.b3 = 'R'; blk.aa = aa_list[17]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 0; blk.b3 = 'N'; blk.aa = aa_list[4]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 1; blk.b3 = 'N'; blk.aa = aa_list[1]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 2; blk.b3 = 'Y'; blk.aa = aa_list[10]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 2; blk.b3 = 'R'; blk.aa = aa_list[13]; blocks.push_back(blk);
    blk.n1 = 3; blk.n2 = 3; blk.b3 = 'N'; blk.aa = aa_list[0]; blocks.push_back(blk);

    generate_block_groups();

    return;
}






bool GeneticCode::differ_in_one_position(Block b1, Block b2) { //auxilliary function for biosynthetic model generation

    if (b1.n1 == b2.n1 && b1.n2 == b2.n2) return true;
    if (b1.n1 == b2.n1 || b1.n2 == b2.n2) {
        if ( (b1.b3 == 'Y' && b2.b3 == 'R') || (b1.b3 == 'R' && b2.b3 == 'Y') ) return false;
        if ( (b1.b3 == 'H' && b2.b3 == 'G') || (b1.b3 == 'G' && b2.b3 == 'H') ) return false;
        if ( (b1.b3 == 'Y' && b2.b3 == 'G') || (b1.b3 == 'G' && b2.b3 == 'Y') ) return false;
        return true;
    }

    return false;
}






double GeneticCode::get_score() {

    qSort(blocks_N.begin(), blocks_N.end());
    qSort(blocks_H.begin(), blocks_H.end());
    qSort(blocks_RY.begin(), blocks_RY.end());
    qSort(blocks_G.begin(), blocks_G.end());

    score_1 = score_3_1 = score_3_2 = 0.0;

    sym_word_1.clear();
    sym_word_2.clear();
    sym_word_4.clear();
    sym_word_5.clear();

    // WHOLE GROUP
    str1.clear();
    str2.clear();
    for (int k = 0; k < blocks_N.size(); ++k ) {
        str1.push_back(blocks_N[k].b1() );
        str2.push_back(blocks_N[k].b2() );
    }

    // check for ambiguous positions
    ambigs1.clear();
    ambigs2.clear();
    ambigs_pos.clear();
    ambigs_leng.clear();
    int k = 0;
    while (true) {
        if (k >= blocks_N.size() - 1) break;
        am_leng = blocks_N.count(blocks_N[k]);
        if ( am_leng > 1 ) {
            ambigs_pos.push_back(k);
            ambigs_leng.push_back(am_leng);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k; e < k + am_leng; ++e) perm_str.push_back(str1[e]);
            permutations(0, am_leng - 1);
            ambigs1.push_back(tmp_str_list);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k; e < k + am_leng; ++e) perm_str.push_back(str2[e]);
            permutations(0, am_leng - 1);
            ambigs2.push_back(tmp_str_list);
            k += am_leng;
        }
        else k++;
    }

    if ( ambigs1.size() > 0 ) {
        generate_ambig_combinations();
        generate_strings();
        am_leng = 0;
        for (int i = 0; i < ambigs_leng.size(); ++i) am_leng += ambigs_leng[i];
        str1 = all_str1[0];
        str2 = all_str2[0];
        min_score_global = analyze_symmetries(str1);
        sym_word_1 = sym_word;
        min_score_global += analyze_symmetries(str2);
        sym_word_2 = sym_word;
        max_score_global = min_score_global;
        for (int i = 1; i < all_str1.size(); ++i ) { // size of all_str1 is equal to size of all_str2

            str1 = all_str1[i];
            str2 = all_str2[i];
            tmp_score = analyze_symmetries(str1);
            sym_word_tmp1 = sym_word;
            tmp_score += analyze_symmetries(str2);
            sym_word_tmp2 = sym_word;
            if (min_score_global > tmp_score) min_score_global = tmp_score;
            if (max_score_global < tmp_score) {
                max_score_global = tmp_score;
                sym_word_1 = sym_word_tmp1;
                sym_word_2 = sym_word_tmp2;
            }
        }
        if (max_score_global > min_score_global) score_1 = max_score_global - ambig_penalty(am_leng);
        else score_1 = max_score_global;

    }
    else {
        score_1 = analyze_symmetries(str1);
        sym_word_1 = sym_word;
        score_1 += analyze_symmetries(str2);
        sym_word_2 = sym_word;
    }



// Split group - one direction
    str1.clear();
    str2.clear();
    for (k = 0; k < blocks_H.size(); ++k ) {
        str1.push_back(blocks_H[k].b1() );
        str2.push_back(blocks_H[k].b2() );
    }
    for (k = 0; k < blocks_RY.size(); ++k ) {
        str1.push_back(blocks_RY[k].b1() );
        str2.push_back(blocks_RY[k].b2() );
    }
    for (k = 0; k < blocks_G.size(); ++k ) {
        str1.push_back(blocks_G[k].b1() );
        str2.push_back(blocks_G[k].b2() );
    }
    ambigs1.clear();
    ambigs2.clear();
    ambigs_pos.clear();
    ambigs_leng.clear();
    k = 0;
    while (true) {
        if (k >= blocks_H.size() - 1) break;
        am_leng = blocks_H.count(blocks_H[k]);
        if ( am_leng > 1 ) {
            ambigs_pos.push_back(k);
            ambigs_leng.push_back(am_leng);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k; e < k + am_leng; ++e) perm_str.push_back(str1[e]);
            permutations(0, am_leng - 1);
            ambigs1.push_back(tmp_str_list);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k; e < k + am_leng; ++e) perm_str.push_back(str2[e]);
            permutations(0, am_leng - 1);
            ambigs2.push_back(tmp_str_list);
            k += am_leng;
        }
        else k++;
    }
    k = 0;
    prev_L = blocks_H.size();
    while (true) {
        if (k >= blocks_RY.size() - 1) break;
        am_leng = blocks_RY.count(blocks_RY[k]);
        if ( am_leng > 1 ) {
            ambigs_pos.push_back(k + prev_L);
            ambigs_leng.push_back(am_leng);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str1[e]);
            permutations(0, am_leng - 1);
            ambigs1.push_back(tmp_str_list);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str2[e]);
            permutations(0, am_leng - 1);
            ambigs2.push_back(tmp_str_list);
            k += am_leng;
        }
        else k++;
    }

    k = 0;
    prev_L = blocks_H.size() + blocks_RY.size();
    while (true) {
        if (k >= blocks_G.size() - 1) break;
        am_leng = blocks_G.count(blocks_G[k]);
        if ( am_leng > 1 ) {
            ambigs_pos.push_back(k + prev_L);
            ambigs_leng.push_back(am_leng);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str1[e]);
            permutations(0, am_leng - 1);
            ambigs1.push_back(tmp_str_list);
            tmp_str_list.clear();
            perm_str.clear();
            for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str2[e]);
            permutations(0, am_leng - 1);
            ambigs2.push_back(tmp_str_list);
            k += am_leng;
        }
        else k++;
    }

    if ( ambigs1.size() > 0 ) {
        generate_ambig_combinations();
        generate_strings();
        am_leng = 0;
        for (int i = 0; i < ambigs_leng.size(); ++i) am_leng += ambigs_leng[i];
        str1 = all_str1[0];
        str2 = all_str2[0];
        min_score_global = analyze_symmetries(str1);
        sym_word_4 = sym_word;
        min_score_global += analyze_symmetries(str2);
        sym_word_5 = sym_word;
        max_score_global = min_score_global;
        for (int i = 1; i < all_str1.size(); ++i ) {

            str1 = all_str1[i];
            str2 = all_str2[i];
            tmp_score = analyze_symmetries(str1);
            sym_word_tmp1 = sym_word;
            tmp_score += analyze_symmetries(str2);
            sym_word_tmp2 = sym_word;
            if (min_score_global > tmp_score) min_score_global = tmp_score;
            if (max_score_global < tmp_score) {
                max_score_global = tmp_score;
                sym_word_4 = sym_word_tmp1;
                sym_word_5 = sym_word_tmp2;
            }
        }
        if (max_score_global > min_score_global) score_3_1 = max_score_global - ambig_penalty(am_leng);
        else score_3_1 = max_score_global;

    }
    else {
        score_3_1 = analyze_symmetries(str1);
        sym_word_4 = sym_word;
        score_3_1 += analyze_symmetries(str2);
        sym_word_5 = sym_word;
    }


// Split group - another direction
    if (blocks_G.size() > 0) {
        str1.clear();
        str2.clear();
        for (k = 0; k < blocks_G.size(); ++k ) {
            str1.push_back(blocks_G[k].b1() );
            str2.push_back(blocks_G[k].b2() );
        }
        for (k = 0; k < blocks_RY.size(); ++k ) {
            str1.push_back(blocks_RY[k].b1() );
            str2.push_back(blocks_RY[k].b2() );
        }
        for (k = 0; k < blocks_H.size(); ++k ) {
            str1.push_back(blocks_H[k].b1() );
            str2.push_back(blocks_H[k].b2() );
        }
        ambigs1.clear();
        ambigs2.clear();
        ambigs_pos.clear();
        ambigs_leng.clear();
        k = 0;
        while (true) {
            if (k >= blocks_G.size() - 1) break;
            am_leng = blocks_G.count(blocks_G[k]);
            if ( am_leng > 1 ) {
                ambigs_pos.push_back(k);
                ambigs_leng.push_back(am_leng);
                tmp_str_list.clear();
                perm_str.clear();
                for (int e = k; e < k + am_leng; ++e) perm_str.push_back(str1[e]);
                permutations(0, am_leng - 1);
                ambigs1.push_back(tmp_str_list);
                tmp_str_list.clear();
                perm_str.clear();
                for (int e = k; e < k + am_leng; ++e) perm_str.push_back(str2[e]);
                permutations(0, am_leng - 1);
                ambigs2.push_back(tmp_str_list);
                k += am_leng;
            }
            else k++;
        }
        k = 0;
        prev_L = blocks_G.size();

        while (true) {

            if (k >= blocks_RY.size() - 1) break;
            am_leng = blocks_RY.count(blocks_RY[k]);
            if ( am_leng > 1 ) {
                ambigs_pos.push_back(k + prev_L);
                ambigs_leng.push_back(am_leng);
                tmp_str_list.clear();
                perm_str.clear();
                for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str1[e]);
                permutations(0, am_leng - 1);
                ambigs1.push_back(tmp_str_list);
                tmp_str_list.clear();
                perm_str.clear();
                for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str2[e]);
                permutations(0, am_leng - 1);
                ambigs2.push_back(tmp_str_list);
                k += am_leng;
            }
            else k++;
        }

        k = 0;
        prev_L = blocks_G.size() + blocks_RY.size();

        while (true) {

            if (k >= blocks_H.size() - 1) break;
            am_leng = blocks_H.count(blocks_H[k]);
            if ( am_leng > 1 ) {
                ambigs_pos.push_back(k + prev_L);
                ambigs_leng.push_back(am_leng);
                tmp_str_list.clear();
                perm_str.clear();
                for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str1[e]);
                permutations(0, am_leng - 1);
                ambigs1.push_back(tmp_str_list);
                tmp_str_list.clear();
                perm_str.clear();
                for (int e = k + prev_L; e < k + prev_L + am_leng; ++e) perm_str.push_back(str2[e]);
                permutations(0, am_leng - 1);
                ambigs2.push_back(tmp_str_list);
                k += am_leng;
            }
            else k++;
        }

        if ( ambigs1.size() > 0 ) {
            generate_ambig_combinations();
            generate_strings();
            am_leng = 0;
            for (int i = 0; i < ambigs_leng.size(); ++i) am_leng += ambigs_leng[i];
            str1 = all_str1[0];
            str2 = all_str2[0];
            min_score_global = analyze_symmetries(str1);
            sym_word_4 = sym_word;
            min_score_global += analyze_symmetries(str2);
            sym_word_5 = sym_word;
            max_score_global = min_score_global;
            for (int i = 1; i < all_str1.size(); ++i ) {

                str1 = all_str1[i];
                str2 = all_str2[i];
                tmp_score = analyze_symmetries(str1);
                sym_word_tmp1 = sym_word;
                tmp_score += analyze_symmetries(str2);
                sym_word_tmp2 = sym_word;
                if (min_score_global > tmp_score) min_score_global = tmp_score;
                if (max_score_global < tmp_score) {

                    max_score_global = tmp_score;
                    sym_word_4 = sym_word_tmp1;
                    sym_word_5 = sym_word_tmp2;
                }
            }
            if (max_score_global > min_score_global) score_3_2 = max_score_global - ambig_penalty(am_leng);
            else score_3_2 = max_score_global;

        }
        else {
            score_3_2 = analyze_symmetries(str1);
            sym_word_4 = sym_word;
            score_3_2 += analyze_symmetries(str2);
            sym_word_5 = sym_word;
        }
    }


    total_score = score_1 + max(score_3_1, score_3_2);
    return total_score; // ( total_score<0.0 ? 0.0 : total_score );
}



double GeneticCode::analyze_symmetries(Vc str) {

    L = str.size();
    if (L < 4) return double(L);
    uneven = L % 2;
    Leff = L - uneven; // effective length, which is L if L is even, and L-1 if L is odd

    sym_word.clear();

    Nt = Na = Ng = Nc = 0;
    for (int k = 0; k < L; ++k) {
        if (k == (L / 2) + 1 && uneven > 0) continue;
        switch (str[k]) {
        case 'T': Nt++; break;
        case 'G': Ng++; break;
        case 'C': Nc++; break;
        case 'A': Na++; break;
        default: break;
        }
    }

    Nr = Na + Ng;
    Ny = Nt + Nc;
    Ns = Nc + Ng;
    Nw = Nt + Na;
    Nk = Ng + Nt;
    Nm = Na + Nc;

    for (int k = 0; k < reg.size(); ++k) reg[k] = 0;

    max_score = 0.0;
    score = 0.0;

    // check direct RY mirror symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !both_R_or_Y(str[k], str[L - k - 1] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nr > 0 ? Nr * log(double(Nr) / double(Leff)) : 0.0) +
                           (Ny > 0 ? Ny * log(double(Ny) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_dir * Leff;
        if ( max_score < score) max_score = score;
        reg[0] = int(score);
        sym_word = decode_sym(0);
    }
    // check inverted RY mirror symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !RY_inversion(str[k], str[L - k - 1] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nr > 0 ? Nr * log(double(Nr) / double(Leff)) : 0.0) +
                           (Ny > 0 ? Ny * log(double(Ny) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_inv * Leff;
        if ( max_score < score) { max_score = score; sym_word = decode_sym(1);}
        reg[1] = int(score);
    }

    // check direct SW mirror symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !both_S_or_W(str[k], str[L - k - 1] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Ns > 0 ? Ns * log(double(Ns) / double(Leff)) : 0.0) +
                           (Nw > 0 ? Nw * log(double(Nw) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_dir * Leff;
        if ( max_score < score) { max_score = score; sym_word = decode_sym(2);}
        reg[2] = int(score);
    }
    // check inverted SW mirror symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !SW_inversion(str[k], str[L - k - 1] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Ns > 0 ? Ns * log(double(Ns) / double(Leff)) : 0.0) +
                           (Nw > 0 ? Nw * log(double(Nw) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_inv * Leff;
        if ( max_score < score) {max_score = score; sym_word = decode_sym(3);}
        reg[3] = int(score);
    }

    // check direct KM mirror symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !both_K_or_M(str[k], str[L - k - 1] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nk > 0 ? Nk * log(double(Nk) / double(Leff)) : 0.0) +
                           (Nm > 0 ? Nm * log(double(Nm) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_dir * Leff;
        if ( max_score < score) {max_score = score; sym_word = decode_sym(4);}
        reg[4] = int(score);
    }
    // check inverted KM mirror symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !KM_inversion(str[k], str[L - k - 1] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nk > 0 ? Nk * log(double(Nk) / double(Leff)) : 0.0) +
                           (Nm > 0 ? Nm * log(double(Nm) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_inv * Leff;
        if ( max_score < score) {max_score = score; sym_word = decode_sym(5);}
        reg[5] = int(score);
    }

    score = max_score;

    if (max_score > 0.0) { // if there are no symmetries in binary coding, there are surely no symmetries in quaternary coding, that's why this 'if'

        shannon_weight = -((Nt > 0 ? Nt * log(double(Nt) / double(Leff)) : 0.0) +
                           (Nc > 0 ? Nc * log(double(Nc) / double(Leff)) : 0.0) +
                           (Na > 0 ? Na * log(double(Na) / double(Leff)) : 0.0) +
                           (Ng > 0 ? Ng * log(double(Ng) / double(Leff)) : 0.0) ) / double(Leff);

        shannon_weight /= shannon_weight_max_4; // normalization to maximum entropy
        // check ordinary mirror symmetry
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != str[L - k - 1] ) { symm = false; break; }
        if ( symm ) { score = shannon_weight * Leff; reg[6] = int(score); sym_word = decode_sym(6);}
        // check mirror symmetry coupled with a-t,c-g inversion
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != at_cg(str[L - k - 1]) ) { symm = false; break; }
        if ( symm ) { score = quaternary_weight_inv * shannon_weight * Leff; reg[7] = int(score); sym_word = decode_sym(7);}
        // check mirror symmetry coupled with a-g,c-t inversion
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != ag_ct(str[L - k - 1]) ) { symm = false; break; }
        if ( symm ) { score = quaternary_weight_inv * shannon_weight * Leff; reg[8] = int(score); sym_word = decode_sym(8);}
        // check mirror symmetry coupled with a-c,t-g inversion
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != ac_tg(str[L - k - 1]) ) { symm = false; break; }
        if ( symm ) { score = quaternary_weight_inv * shannon_weight * Leff; reg[9] = int(score); sym_word = decode_sym(9);}

        if (max_score < score ) max_score = score;

    }

    mirror_score = max_score;

    // The same procedures for translational symmetries

    max_score = 0.0;
    score = 0.0;
    // check direct RY translation symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !both_R_or_Y(str[k], str[L / 2 + uneven + k] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nr > 0 ? Nr * log(double(Nr) / double(Leff)) : 0.0) +
                           (Ny > 0 ? Ny * log(double(Ny) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_dir * Leff;
        if ( max_score < score) { max_score = score; if (score > mirror_score) sym_word = decode_sym(10);}
        reg[10] = int(score);
    }
    // check inverted RY translation symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !RY_inversion(str[k], str[L / 2 + uneven + k] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nr > 0 ? Nr * log(double(Nr) / double(Leff)) : 0.0) +
                           (Ny > 0 ? Ny * log(double(Ny) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_inv * Leff;
        if ( max_score < score) {max_score = score; if (score > mirror_score) sym_word = decode_sym(11);}
        reg[11] = int(score);
    }

    // check direct SW translation symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !both_S_or_W(str[k], str[L / 2 + uneven + k] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Ns > 0 ? Ns * log(double(Ns) / double(Leff)) : 0.0) +
                           (Nw > 0 ? Nw * log(double(Nw) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_dir * Leff;
        if ( max_score < score) {max_score = score; if (score > mirror_score) sym_word = decode_sym(12);}
        reg[12] = int(score);
    }
    // check inverted SW translation symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !SW_inversion(str[k], str[L / 2 + uneven + k] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Ns > 0 ? Ns * log(double(Ns) / double(Leff)) : 0.0) +
                           (Nw > 0 ? Nw * log(double(Nw) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_inv * Leff;
        if ( max_score < score) {max_score = score; if (score > mirror_score) sym_word = decode_sym(13);}
        reg[13] = int(score);
    }

    // check direct KM translation symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !both_K_or_M(str[k], str[L / 2 + uneven + k] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nk > 0 ? Nk * log(double(Nk) / double(Leff)) : 0.0) +
                           (Nm > 0 ? Nm * log(double(Nm) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_dir * Leff;
        if ( max_score < score) { max_score = score; if (score > mirror_score) sym_word = decode_sym(14);}
        reg[14] = int(score);
    }
    // check inverted SW translation symmetry
    symm = true;
    for (int k = 0; k < L / 2; ++k)
        if ( !KM_inversion(str[k], str[L / 2 + uneven + k] ) )  {symm = false; break;}
    if (symm) {
        shannon_weight = -((Nk > 0 ? Nk * log(double(Nk) / double(Leff)) : 0.0) +
                           (Nm > 0 ? Nm * log(double(Nm) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_2;
        score = shannon_weight * binary_weight_inv * Leff;
        if ( max_score < score) {max_score = score; if (score > mirror_score) sym_word = decode_sym(15);}
        reg[15] = int(score);
    }

    score = max_score;

    if (max_score > 0.0) { // if there are no symmetries in binary coding, there are surely no symmetries in quaternary coding, that's why this 'if'

        shannon_weight = -((Nt > 0 ? Nt * log(double(Nt) / double(Leff)) : 0.0) +
                           (Nc > 0 ? Nc * log(double(Nc) / double(Leff)) : 0.0) +
                           (Na > 0 ? Na * log(double(Na) / double(Leff)) : 0.0) +
                           (Ng > 0 ? Ng * log(double(Ng) / double(Leff)) : 0.0) ) / double(Leff);
        shannon_weight /= shannon_weight_max_4; // normalization to maximum entropy
        // check ordinary translation symmetry
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != str[L / 2 + uneven + k] ) { symm = false; break; }
        if ( symm ) { score = shannon_weight * Leff; reg[16] = int(score); if (score > mirror_score) sym_word = decode_sym(16);}
        // check translation symmetry coupled with a-t,c-g inversion
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != at_cg(str[L / 2 + uneven + k]) ) { symm = false; break; }
        if ( symm ) { score = quaternary_weight_inv * shannon_weight * Leff; if (score > mirror_score) reg[17] = int(score); sym_word = decode_sym(17);}
        // check translation symmetry coupled with a-g,c-t inversion
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != ag_ct(str[L / 2 + uneven + k]) ) { symm = false; break; }
        if ( symm ) { score = quaternary_weight_inv * shannon_weight * Leff; if (score > mirror_score) reg[18] = int(score); sym_word = decode_sym(18);}
        // check translation symmetry coupled with a-c,t-g inversion
        symm = true;
        for (int k = 0; k < L / 2; ++k) if ( str[k] != ac_tg(str[L / 2 + uneven + k]) ) { symm = false; break; }
        if ( symm ) { score = quaternary_weight_inv * shannon_weight * Leff; if (score > mirror_score) reg[19] = int(score); sym_word = decode_sym(19);}

        if (max_score < score ) max_score = score;

    }

    return ( max_score < mirror_score ? mirror_score : max_score);

}




void GeneticCode::generate_ambig_combinations() {

    ambig_combinations.clear();

    ambig_numbers.clear();
    for (unsigned int i = 0; i < ambigs1.size(); ++i) {

        numbers.clear();
        for (unsigned int j = 0; j < ambigs1[i].size(); ++j) {

            numbers.push_back(j);
            //cout << j;
        }
        ambig_numbers.push_back(numbers);
        //cout << endl;

    }

    Vd vd;

    for (Vvi::const_iterator it = ambig_numbers.begin();
            it != ambig_numbers.end();
            ++it) {
        assisst d = {(*it).begin(), (*it).end(), (*it).begin()};
        vd.push_back(d);
    }


    while (1) {

        Vi result;
        for (Vd::const_iterator it = vd.begin(); it != vd.end(); it++) {
            result.push_back(*(it->at));
        }
        ambig_combinations.push_back(result);

        for (Vd::iterator it = vd.begin(); ; ) {
            ++(it->at);
            if (it->at == it->end) {
                if (it + 1 == vd.end()) {
                    return;
                } else {
                    it->at = it->begin;
                    ++it;
                }
            } else {
                break;
            }
        }
    }

}


void GeneticCode::generate_strings() {

    // generating all strings
    all_str1.clear(); // Vvc
    all_str2.clear();
    tmp_str1.clear();
    tmp_str2.clear();
    for (unsigned int j = 0; j < str1.size(); ++j) tmp_str1.push_back(str1[j]);
    for (unsigned int j = 0; j < str2.size(); ++j) tmp_str2.push_back(str2[j]);

    for (unsigned int i = 0; i < ambig_combinations.size(); ++i) {

        for (unsigned int j = 0; j < ambigs_pos.size(); ++j) {

            for (int k = 0; k < ambigs_leng[j]; ++k) {
                tmp_str1[ambigs_pos[j] + k] = ambigs1[j][ ambig_combinations[i][j] ][k];
                tmp_str2[ambigs_pos[j] + k] = ambigs2[j][ ambig_combinations[i][j] ][k];
            }
        }

        all_str1.push_back(tmp_str1);
        all_str2.push_back(tmp_str2);
    }
}


void GeneticCode::permutations(int start, int end) { // tmp_str_list must be cleared before calling this function

    if (start == end) {
        tmp_str_list.push_back(perm_str);
    }
    else {

        for (int kkk = start; kkk <= end; kkk++)
        {
            swap(start, kkk);
            permutations(start + 1, end);
            swap(start, kkk);
        }
    }
}


void GeneticCode::swap(int iii, int jjj) {

	temp_char = perm_str[iii];
	perm_str[iii] = perm_str[jjj];
	perm_str[jjj] = temp_char;
}


char GeneticCode::at_cg( char base ) {

	switch (base ){
		case 'A': return 'T';
		case 'T': return 'A';
		case 'G': return 'C';
		case 'C': return 'G';
		default: return '0';
	}
}


char GeneticCode::ag_ct( char base ) {

	switch (base ){
		case 'A': return 'G';
		case 'G': return 'A';
		case 'T': return 'C';
		case 'C': return 'T';
		default: return '0';
	}
}


char GeneticCode::ac_tg( char base ) {

	switch (base ){
		case 'A': return 'C';
		case 'C': return 'A';
		case 'G': return 'T';
		case 'T': return 'G';
		default: return '0';
	}
}


bool GeneticCode::both_R_or_Y(char c1, char c2) {

    if (c1 == 'T' || c1 == 'C' || c1 == 'Y')
        if (c2 == 'T' || c2 == 'C' || c2 == 'Y') return true;
    if (c1 == 'A' || c1 == 'G' || c1 == 'R')
        if (c2 == 'A' || c2 == 'G' || c2 == 'R') return true;

    return false;
}


bool GeneticCode::both_S_or_W(char c1, char c2) {

    if (c1 == 'A' || c1 == 'T')
        if (c2 == 'A' || c2 == 'T') return true;
    if (c1 == 'C' || c1 == 'G')
        if (c2 == 'C' || c2 == 'G') return true;

    return false;
}


bool GeneticCode::both_K_or_M(char c1, char c2) {

    if (c1 == 'A' || c1 == 'C')
        if (c2 == 'A' || c2 == 'C') return true;
    if (c1 == 'T' || c1 == 'G')
        if (c2 == 'T' || c2 == 'G') return true;

    return false;
}


bool GeneticCode::RY_inversion(char c1, char c2) {

    if (c1 == 'T' || c1 == 'C')
        if (c2 == 'A' || c2 == 'G') return true;
    if (c1 == 'A' || c1 == 'G')
        if (c2 == 'T' || c2 == 'C') return true;

    return false;
}


bool GeneticCode::SW_inversion(char c1, char c2) {

    if (c1 == 'A' || c1 == 'T')
        if (c2 == 'C' || c2 == 'G') return true;
    if (c1 == 'C' || c1 == 'G')
        if (c2 == 'A' || c2 == 'T') return true;

    return false;
}


bool GeneticCode::KM_inversion(char c1, char c2) {

    if (c1 == 'A' || c1 == 'C')
        if (c2 == 'T' || c2 == 'G') return true;
    if (c1 == 'T' || c1 == 'G')
        if (c2 == 'A' || c2 == 'C') return true;

    return false;
}


void GeneticCode::output_codogram() {

    cout << "Total sc: " << total_score << endl;
    cout << "Score_upper: " << score_1 << endl;
    cout << "Score_lower: " << max(score_3_1, score_3_2) << endl;


    cout << "Detected symmetries:" << endl;
    cout << "String 1:... " << sym_word_1.toLocal8Bit().data() << endl;
    cout << "String 2:... " << sym_word_2.toLocal8Bit().data() << endl;
    cout << "String 4:... " << sym_word_4.toLocal8Bit().data() << endl;
    cout << "String 5:... " << sym_word_5.toLocal8Bit().data() << endl;

    tmp = 0;
    for (int i = 0; i < ambigs_leng.size(); ++i) tmp += ambigs_leng[i];
    cout << "# of ambiguous positions: " << tmp << endl;


    generate_block_groups();

    qSort(blocks_N.begin(), blocks_N.end());
    qSort(blocks_H.begin(), blocks_H.end());
    qSort(blocks_RY.begin(), blocks_RY.end());
    qSort(blocks_G.begin(), blocks_G.end());

// 5' strings
    cout << "  ";
    for (int k = 0; k < blocks_N.size(); ++k) cout << blocks_N[k].b1();
    cout << "     ";
    for (int k = 0; k < blocks_H.size(); ++k) cout << blocks_H[k].b1();
    cout << "  ";
    for (int k = 0; k < blocks_RY.size(); ++k) cout << blocks_RY[k].b1();
    cout << "  ";
    for (int k = 0; k < blocks_G.size(); ++k) cout << blocks_G[k].b1();
    cout << endl << "  ";
// center strings
    for (int k = 0; k < blocks_N.size(); ++k) cout << blocks_N[k].b2();
    cout << "     ";
    for (int k = 0; k < blocks_H.size(); ++k) cout << blocks_H[k].b2();
    cout << "  ";
    for (int k = 0; k < blocks_RY.size(); ++k) cout << blocks_RY[k].b2();
    cout << "  ";
    for (int k = 0; k < blocks_G.size(); ++k) cout << blocks_G[k].b2();
    cout << endl << "  ";
// 3' strings
    for (int k = 0; k < blocks_N.size(); ++k) cout << blocks_N[k].b3;
    cout << "     ";
    for (int k = 0; k < blocks_H.size(); ++k) cout << blocks_H[k].b3;
    cout << "  ";
    for (int k = 0; k < blocks_RY.size(); ++k) cout << blocks_RY[k].b3;
    cout << "  ";
    for (int k = 0; k < blocks_G.size(); ++k) cout << blocks_G[k].b3;
    cout << endl << "  ";

    //otput nucleon numbers below the codogram
    for (int k = 0; k < blocks_N.size(); ++k) cout << blocks_N[k].aa.nc / 100;
    cout << "     ";
    for (int k = 0; k < blocks_H.size(); ++k) cout << blocks_H[k].aa.nc / 100;
    cout << "  ";
    for (int k = 0; k < blocks_RY.size(); ++k) cout << blocks_RY[k].aa.nc / 100;
    cout << "  ";
    for (int k = 0; k < blocks_G.size(); ++k) cout << blocks_G[k].aa.nc / 100;
    cout << endl << "  ";


    for (int k = 0; k < blocks_N.size(); ++k) cout << (blocks_N[k].aa.nc - 100 * (blocks_N[k].aa.nc / 100)) / 10;
    cout << "     ";
    for (int k = 0; k < blocks_H.size(); ++k) cout << (blocks_H[k].aa.nc - 100 * (blocks_H[k].aa.nc / 100)) / 10;
    cout << "  ";
    for (int k = 0; k < blocks_RY.size(); ++k) cout << (blocks_RY[k].aa.nc - 100 * (blocks_RY[k].aa.nc / 100)) / 10;
    cout << "  ";
    for (int k = 0; k < blocks_G.size(); ++k) cout << (blocks_G[k].aa.nc - 100 * (blocks_G[k].aa.nc / 100)) / 10;
    cout << endl << "  ";


    for (int k = 0; k < blocks_N.size(); ++k) cout << blocks_N[k].aa.nc % 10;
    cout << "     ";
    for (int k = 0; k < blocks_H.size(); ++k) cout << blocks_H[k].aa.nc % 10;
    cout << "  ";
    for (int k = 0; k < blocks_RY.size(); ++k) cout << blocks_RY[k].aa.nc % 10;
    cout << "  ";
    for (int k = 0; k < blocks_G.size(); ++k) cout << blocks_G[k].aa.nc % 10;
    cout << endl << endl << endl;

}


QString GeneticCode::decode_sym(int symnum) {

    switch (symnum) {

        case 0: return "mirror_RY";
        case 1: return "mirror_RY_inverted";
        case 2: return "mirror_SW";
        case 3: return "mirror_SW_inverted";
        case 4: return "mirror_KM";
        case 5: return "mirror_KM_inverted";
        case 6: return "mirror symmetry";
        case 7: return "mirror with A-T:C-G inversion";
        case 8: return "mirror with A-G:C-T inversion";
        case 9: return "mirror with A-C:T-G inversion";
        case 10: return "translation_RY";
        case 11: return "translation_RY_inverted";
        case 12: return "translation_SW";
        case 13: return "translation_SW_inverted";
        case 14: return "translation_KM";
        case 15: return "translation_KM_inverted";
        case 16: return "translation symmetry";
        case 17: return "translation with A-T:C-G inversion";
        case 18: return "translation with A-G:C-T inversion";
        case 19: return "translation with A-C:T-G inversion";
        default: return "?";

    }
    /*
    if (reg[0]>0) { sss->append("RY_mir("); sss->append(QString::number(reg[0])); sss->append(")    "); }
    if (reg[1]>0) { sss->append("RY_mir_inv("); sss->append(QString::number(reg[1])); sss->append(")    "); }
    if (reg[2]>0) { sss->append("SW_mir("); sss->append(QString::number(reg[2])); sss->append(")    "); }
    if (reg[3]>0) { sss->append("SW_mir_inv("); sss->append(QString::number(reg[3])); sss->append(")    "); }
    if (reg[4]>0) { sss->append("KM_mir("); sss->append(QString::number(reg[4])); sss->append(")    "); }
    if (reg[5]>0) { sss->append("KM_mir_inv("); sss->append(QString::number(reg[5])); sss->append(")    "); }
    if (reg[6]>0) { sss->append("mir("); sss->append(QString::number(reg[6])); sss->append(")    "); }
    if (reg[7]>0) { sss->append("mir_AT-CG("); sss->append(QString::number(reg[7])); sss->append(")    "); }
    if (reg[8]>0) { sss->append("mir_AG-CT("); sss->append(QString::number(reg[8])); sss->append(")    "); }
    if (reg[9]>0) { sss->append("mir_AC-TG("); sss->append(QString::number(reg[9])); sss->append(")    "); }
    if (reg[10]>0) { sss->append("RY_tr("); sss->append(QString::number(reg[10])); sss->append(")    "); }
    if (reg[11]>0) { sss->append("RY_tr_inv("); sss->append(QString::number(reg[11])); sss->append(")    "); }
    if (reg[12]>0) { sss->append("SW_tr("); sss->append(QString::number(reg[12])); sss->append(")    "); }
    if (reg[13]>0) { sss->append("SW_tr_inv("); sss->append(QString::number(reg[13])); sss->append(")    "); }
    if (reg[14]>0) { sss->append("KM_tr("); sss->append(QString::number(reg[14])); sss->append(")    "); }
    if (reg[15]>0) { sss->append("KM_tr_inv("); sss->append(QString::number(reg[15])); sss->append(")    "); }
    if (reg[16]>0) { sss->append("tr("); sss->append(QString::number(reg[16])); sss->append(")    "); }
    if (reg[17]>0) { sss->append("tr_AT-CG("); sss->append(QString::number(reg[17])); sss->append(")    "); }
    if (reg[18]>0) { sss->append("tr_AG-CT("); sss->append(QString::number(reg[18])); sss->append(")    "); }
    if (reg[19]>0) { sss->append("tr_AC-TG("); sss->append(QString::number(reg[19])); sss->append(")    "); }
    */
}


bool GeneticCode::check_any_transformation() {

    if (blocks_N.size() != 8) return false;

    transf1 = true;
    for (int i = 0; i < 8; ++i) {

        for (int j = 0; j < 8; ++j) {

            if (blocks_N[i].b1() == at_cg(blocks_N[j].b1()) && blocks_N[i].b2() == at_cg(blocks_N[j].b2()) ) {

                transf1 = false;
                break;
            }
        }
        if (!transf1) break;
    }

    transf2 = true;
    for (int i = 0; i < 8; ++i) {

        for (int j = 0; j < 8; ++j) {

            if (blocks_N[i].b1() == ag_ct(blocks_N[j].b1()) && blocks_N[i].b2() == ag_ct(blocks_N[j].b2()) ) {

                transf2 = false;
                break;
            }
        }
        if (!transf2) break;
    }

    transf3 = true;
    for (int i = 0; i < 8; ++i) {

        for (int j = 0; j < 8; ++j) {

            if (blocks_N[i].b1() == ac_tg(blocks_N[j].b1()) && blocks_N[i].b2() == ac_tg(blocks_N[j].b2()) ) {

                transf3 = false;
                break;
            }
        }
        if (!transf3) break;
    }

    return (transf1 || transf2 || transf3);

}


GeneticCode::GeneticCode() {

	shannon_weight_max_4 = 1.38629;
	shannon_weight_max_2 = 0.693147;
	reg.resize(20);
	binary_weight_dir = 0.5;
	binary_weight_inv = 0.3;
	quaternary_weight_inv = 1.0;
	transformation_score = 12.0;

}



double GeneticCode::ambig_penalty(int qqq) {

    if (qqq < 2 ) return 0.0;
    if (qqq > 2) return pow(2, qqq);
    else return qqq;

}




