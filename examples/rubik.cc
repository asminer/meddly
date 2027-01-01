/*
    Meddly: Multi-terminal and Edge-valued Decision Diagram LibrarY.
    Copyright (C) 2011, Iowa State University Research Foundation, Inc.

    This library is free software: you can redistribute it and/or modify
    it under the terms of the GNU Lesser General Public License as published
    by the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This library is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Lesser General Public License for more details.

    You should have received a copy of the GNU Lesser General Public License
    along with this library.  If not, see <http://www.gnu.org/licenses/>.
*/

/*
    Another Rubik's cube model.

    Corner pieces are named viewing the cube with either UP or DOWN
    on top, and rotated so that the piece is closest.

    Corner orientations are 0, 1, or 2, for how many
    clockwise rotations they are from appearing in "name order".

    Edge pieces are named with priority for Up/Down and then Left/Right.

    Edge orientations are 0 or 1 if we need to flip the piece
    according to "name order".

    Moves are named by the face name as looking directly at the face.
    Names are
        U, for clockwise rotation of Up face
        U', for counter clockwise rotation of Up face
        U2, for Up flip (2 clockwise or counter rotations)
    etc.

 */

#include "meddly/meddly.h"
#include "utils/rsgen_model.h"

#include <cassert>

using namespace MEDDLY;

// #define TEST_EVENTS
// #define DEBUG_EVENTS

//
// OLD Rubik ids
//
// corners
//      0: U, L, F
//      1: U, R, F
//      2: U, R, B
//      3: U, L, B
//      4: D, L, F
//      5: D, R, F
//      6: D, R, B
//      7: D, L, B
//
//  edges
//      0: U,F
//      1: U,R
//      2: U,B
//      3: U,L
//      4: L,F
//      5: R,F
//      6: R,B
//      7: L,B
//      8: D,F
//      9: D,R
//     10: D,B
//     11: D,L
//
// OLD Rubik order for edges:
//      3, 2, 1, 4, 7, 6, 5, 9, 8, 11, 10, 12,
// OLD Rubik order for corners:
//      15, 14, 13, 16, 17, 18, 19, 20,

/*
    Variable names.
    The variable ordering array should map these to levels.
    A level of 0 means that variable is unused in the model
    (e.g., 2x2 cubes, or disabling features).
*/
const unsigned var_UFL_piece    = 0;
const unsigned var_URF_piece    = 1;
const unsigned var_UBR_piece    = 2;
const unsigned var_ULB_piece    = 3;
const unsigned var_DLF_piece    = 4;
const unsigned var_DFR_piece    = 5;
const unsigned var_DRB_piece    = 6;
const unsigned var_DBL_piece    = 7;

const unsigned var_UF_piece     = 8;
const unsigned var_UR_piece     = 9;
const unsigned var_UB_piece     = 10;
const unsigned var_UL_piece     = 11;
const unsigned var_LF_piece     = 12;
const unsigned var_RF_piece     = 13;
const unsigned var_RB_piece     = 14;
const unsigned var_LB_piece     = 15;
const unsigned var_DF_piece     = 16;
const unsigned var_DR_piece     = 17;
const unsigned var_DB_piece     = 18;
const unsigned var_DL_piece     = 19;

const unsigned var_UFL_orient   = 20;
const unsigned var_URF_orient   = 21;
const unsigned var_UBR_orient   = 22;
const unsigned var_ULB_orient   = 23;
const unsigned var_DLF_orient   = 24;
const unsigned var_DFR_orient   = 25;
const unsigned var_DRB_orient   = 26;
const unsigned var_DBL_orient   = 27;

const unsigned var_UF_orient    = 28;
const unsigned var_UR_orient    = 29;
const unsigned var_UB_orient    = 30;
const unsigned var_UL_orient    = 31;
const unsigned var_LF_orient    = 32;
const unsigned var_RF_orient    = 33;
const unsigned var_RB_orient    = 34;
const unsigned var_LB_orient    = 35;
const unsigned var_DF_orient    = 36;
const unsigned var_DR_orient    = 37;
const unsigned var_DB_orient    = 38;
const unsigned var_DL_orient    = 39;

/*
    Piece / position values.
*/
const unsigned UFL_value = var_UFL_piece;
const unsigned URF_value = var_URF_piece;
const unsigned UBR_value = var_UBR_piece;
const unsigned ULB_value = var_ULB_piece;
const unsigned DLF_value = var_DLF_piece;
const unsigned DFR_value = var_DFR_piece;
const unsigned DRB_value = var_DRB_piece;
const unsigned DBL_value = var_DBL_piece;

const unsigned UF_value = var_UF_piece - 8;
const unsigned UR_value = var_UR_piece - 8;
const unsigned UB_value = var_UB_piece - 8;
const unsigned UL_value = var_UL_piece - 8;
const unsigned LF_value = var_LF_piece - 8;
const unsigned RF_value = var_RF_piece - 8;
const unsigned RB_value = var_RB_piece - 8;
const unsigned LB_value = var_LB_piece - 8;
const unsigned DF_value = var_DF_piece - 8;
const unsigned DR_value = var_DR_piece - 8;
const unsigned DB_value = var_DB_piece - 8;
const unsigned DL_value = var_DL_piece - 8;


/*
    Piece/variable names.
    Corner names are in "clockwise" order
    if the cube is rotated so that the corner is closest
    with up/down on top.
 */
const char* const var_names[] = {
    "UFL",      "URF",      "UBR",      "ULB",
    "DLF",      "DFR",      "DRB",      "DBL",

    "UF",       "UR",       "UB",       "UL",
    "LF",       "RF",       "RB",       "LB",
    "DF",       "DR",       "DB",       "DL",

    "orUFL",    "orURF",    "orUBR",    "orULB",
    "orDLF",    "orDFR",    "orDRB",    "orDBL",

    "orUF",     "orUR",     "orUB",     "orUL",
    "orLF",     "orRF",     "orRB",     "orLB",
    "orDF",     "orDR",     "orDB",     "orDL"
};

/*
    How do positions map to tile positions (for I/O)

                   | 0 : 1 : 2 |
                   | 3 : U : 5 |
                   | 6 : 7 : 8 |
       | 9 : 10: 11| 18: 19: 20| 27: 28: 29| 36: 37: 38|
       | 12: L : 14| 21: F : 23| 30: R : 32| 39: B : 41|
       | 15: 16: 17| 24: 25: 26| 33: 34: 35| 42: 43: 44|
                   | 45: 46: 47|
                   | 48: D : 50|
                   | 51: 52: 53|

    Should be in the order of the names.
*/
const int tile_pos[20][3] = {
    { 6, 18, 11},   // UFL
    { 8, 27, 20},   // URF
    { 2, 36, 29},   // UBR
    { 0,  9, 38},   // ULB
    {45, 17, 24},   // DLF
    {47, 26, 33},   // DFR
    {53, 35, 42},   // DRB
    {51, 44, 15},   // DBL

    { 7, 19, -1},   // UF
    { 5, 28, -1},   // UR
    { 1, 37, -1},   // UB
    { 3, 10, -1},   // UL
    {14, 21, -1},   // LF
    {30, 23, -1},   // RF
    {32, 39, -1},   // RB
    {12, 41, -1},   // LB
    {46, 25, -1},   // DF
    {50, 34, -1},   // DR
    {52, 43, -1},   // DB
    {48, 16, -1}    // DL
};

//
// Which level does each variable (using global naming above) belong to
//
static const unsigned old_order[] = {
    30,     // UFL_piece    15
    28,     // URF_piece    14
    26,     // UBR_piece    13
    32,     // ULB_piece    16
    34,     // DLF_piece    17
    36,     // DFR_piece    18
    38,     // DRB_piece    19
    40,     // DBL_piece    20

     6,     // UF_piece     3
     4,     // UR_piece     2
     2,     // UB_piece     1
     8,     // UL_piece     4
    14,     // LF_piece     7
    12,     // RF_piece     6
    10,     // RB_piece     5
    18,     // LB_piece     9
    16,     // DF_piece     8
    22,     // DR_piece     11
    20,     // DB_piece     10
    24,     // DL_piece     12

    29,     // UFL_orient   15
    27,     // URF_orient   14
    25,     // UBR_orient   13
    31,     // ULB_orient   16
    33,     // DLF_orient   17
    35,     // DFR_orient   18
    37,     // DRB_orient   19
    39,     // DBL_orient   20

     5,     // UF_orient    3
     3,     // UR_orient    2
     1,     // UB_orient    1
     7,     // UL_orient    4
    13,     // LF_orient    7
    11,     // RF_orient    6
     9,     // RB_orient    5
    17,     // LB_orient    9
    15,     // DF_orient    8
    21,     // DR_orient    11
    19,     // DB_orient    10
    23      // DL_orient    12
};


class rubik : public rsgen_model {
    public:
        ///
        /// Rotation event base class
        ///
        class rotate : public rsgen_model::event {
            protected:
                const std::vector <int> &order;
                // Do we flip edges
                bool flip_edges;
                // How to rotate A->B orientations
                int AtoBrot;
                // How to rotate B->C orientations
                int BtoCrot;
            public:
                rotate(const char* name, char face, int turns,
                        const std::vector <int> &ord);

            protected:
                /**
                    Build (piece of) a relation with x' = y.
                    Intended for moving pieces in positional encoding.
                        @param  xp_lvl      Level for x'
                        @param  y_lvl       Level for y
                        @param  nochange    If nochange[k] then assume
                                            x'_k = x_k; otherwise no
                                            constraints on x'_k or x_k.
                        @param  r           Edge to store the relation.
                 */
                void xp_equals_y(int xp_lvl, int y_lvl,
                        const std::vector <bool> &nochange, dd_edge &r) const;

                /**
                    Build a relation with x' = reorient(y).
                    Intended for changing corner piece orientations.
                        @param  xp_lvl      Level for x'
                        @param  y_lvl       Level for y
                        @param  delta       Orientation + delta mod 3
                        @param  nochange    If nochange[k] then assume
                                            x'_k = x_k; otherwise no
                                            constraints on x'_k or x_k.
                        @param  r           Edge to store the relation.
                */
                void xp_rotate_y(int xp_lvl, int y_lvl, int delta,
                        const std::vector <bool> &nochange, dd_edge &r) const;

                inline int reorient(int v, int delta) const {
                    return (v+delta)%3;
                }

                /**
                    Build a relation with x' = flip(y).
                    Intended for changing edge piece orientations.
                        @param  xp_lvl      Level for x'
                        @param  y_lvl       Level for y
                        @param  nochange    If nochange[k] then assume
                                            x'_k = x_k; otherwise no
                                            constraints on x'_k or x_k.
                        @param  r           Edge to store the relation.
                */
                void xp_flip_y(int xp_lvl, int y_lvl,
                        const std::vector <bool> &nochange, dd_edge &r) const;

                inline int flip(int v) const {
                    return flip_edges ? 1-v : v;
                }

                // D <- C <- B <- A <- D
                static inline void rotate_left(int &D, int &C, int &B, int &A)
                {
                    int t = D;
                    D = C;
                    C = B;
                    B = A;
                    A = t;
                }

        };  // class rotate

        ///
        /// Rotations for encoding: for each position, which piece is there
        ///
        class pos_rotate : public rotate {
                // 1 rotation will do A -> B -> C -> D -> A
                // 2 rotations will do A -> C -> A; B -> D -> B
                // 3 rotations will do A -> D -> C -> B -> A

                // Corner vars (actual levels, or 0 if disabled)
                int cpA, cpB, cpC, cpD;
                // Corner orientation vars (actual levels, or 0 if disabled)
                int coA, coB, coC, coD;
                // Edge vars (actual levels, or 0 if disabled)
                int epA, epB, epC, epD;
                // Edge orientation vars (actual levels, or 0 if disabled)
                int eoA, eoB, eoC, eoD;

                // New corner vars (ncpA set from cpA, etc.)
                int ncpA, ncpB, ncpC, ncpD;
                // New corner orientation vars (ncoA set from coA, etc.)
                int ncoA, ncoB, ncoC, ncoD;
                // New edge vars (nepA set from epA, etc.)
                int nepA, nepB, nepC, nepD;
                // New edge orientation vars (neoA set from eoA, etc.)
                int neoA, neoB, neoC, neoD;

            public:
                pos_rotate(const char* name, char face, int turns,
                        const std::vector <int> &ord);

                virtual bool fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &);

                virtual bool build_nsf(MEDDLY::dd_edge &R);
        };

        ///
        /// Rotations for encoding: for each position, which piece is there
        ///
        class piece_rotate : public rotate {
                // 1 rotation will do A -> B -> C -> D -> A
                // 2 rotations will do A -> C -> A; B -> D -> B
                // 3 rotations will do A -> D -> C -> B -> A

                // Corner positions
                int cpA, cpB, cpC, cpD;
                // Edge positions
                int epA, epB, epC, epD;

                // New corner positions (if equal to cpA, change to ncpA, etc)
                int ncpA, ncpB, ncpC, ncpD;
                // New edge positions (if equal to epA, change to nepA, etc)
                int nepA, nepB, nepC, nepD;

            public:
                piece_rotate(const char* name, char face, int turns,
                        const std::vector <int> &ord);

                virtual bool fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &);

                virtual bool build_nsf(MEDDLY::dd_edge &R);

            protected:
                inline void add_corner_deltas(MEDDLY::minterm_coll &mtc,
                       int k1, int f1, int t1, int k2, int delta) const
                {
                    if (0==k2 || 0==delta) {
                        mtc.unused().setAllVars(DONT_CARE, DONT_CARE);
                        mtc.unused().setVars(k1, f1, t1);
                        if (k2) {
                            mtc.unused().setVars(k2, DONT_CARE, DONT_CHANGE);
                        }
                        mtc.pushUnused();
                        return;
                    }
                    mtc.unused().setAllVars(DONT_CARE, DONT_CARE);
                    mtc.unused().setVars(k1, f1, t1);
                    mtc.unused().setVars(k2, 0, delta);
                    mtc.pushUnused();
                    mtc.unused().setAllVars(DONT_CARE, DONT_CARE);
                    mtc.unused().setVars(k1, f1, t1);
                    mtc.unused().setVars(k2, 1, (1+delta)%3);
                    mtc.pushUnused();
                    mtc.unused().setAllVars(DONT_CARE, DONT_CARE);
                    mtc.unused().setVars(k1, f1, t1);
                    mtc.unused().setVars(k2, 2, (2+delta)%3);
                    mtc.pushUnused();
                }
                inline void add_edge_deltas(MEDDLY::minterm_coll &mtc,
                       int k1, int f1, int t1, int k2, bool flip) const
                {
                    if (0==k2 || 0==flip) {
                        mtc.unused().setAllVars(DONT_CARE, DONT_CARE);
                        mtc.unused().setVars(k1, f1, t1);
                        if (k2) {
                            mtc.unused().setVars(k2, DONT_CARE, DONT_CHANGE);
                        }
                        mtc.pushUnused();
                        return;
                    }
                    mtc.unused().setAllVars(DONT_CARE, DONT_CARE);
                    mtc.unused().setVars(k1, f1, t1);
                    mtc.unused().setVars(k2, 0, 1);
                    mtc.pushUnused();
                    mtc.unused().setAllVars(DONT_CARE, DONT_CARE);
                    mtc.unused().setVars(k1, f1, t1);
                    mtc.unused().setVars(k2, 1, 0);
                    mtc.pushUnused();
                }
        };


    //
    // Main model object
    //
    public:
        rubik();

        virtual bool process_arg(unsigned &i, const char** argv);
        virtual void show_usage(std::ostream &out, const char* arg0);

        virtual bool build_model(MEDDLY::output &out);
        virtual void build_initial(MEDDLY::minterm_coll &init);

        /// Show a state as a cube
        void show_state(MEDDLY::output &out, const MEDDLY::minterm &mt) const;

    protected:
        inline bool encode_piece() const {
            return ('o' != encode);
        }
        inline bool encode_orientation() const {
            return ('p' != encode);
        }

        inline event* rotate_event(const char* name, char face, int turns) const
        {
            if (1==turns && !rot1) return nullptr;
            if (2==turns && !rot2) return nullptr;
            if (3==turns && !rot3) return nullptr;

            if (for_each_pos_what_cubie) {
                return new pos_rotate(name, face, turns, varorder);
            } else {
                return new piece_rotate(name, face, turns, varorder);
            }
        }

    protected:
        void check_event(MEDDLY::output &out, rsgen_model::event *e,
                const MEDDLY::minterm &from) const;

    private:
        std::vector <int> varorder;

        char size;
            // '2' or '3'

        bool for_each_pos_what_cubie;
            // true: for each position which piece
            // false: for each piece where is it

        char encode;
            // 'p' for pieces only
            // 'o' for orientation only
            // 'b' for both

        bool rot1;  // allow cw rotations
        bool rot2;  // allow flip rotations
        bool rot3;  // allow ccw rotations
        bool rotA;  // did we select all rotations
};

// ******************************************************************
// *                                                                *
// *                     rubik::rotate  methods                     *
// *                                                                *
// ******************************************************************

rubik::rotate::rotate(const char* name, char face, int turns,
        const std::vector <int> &ord) : event(name), order(ord)
{
    assert(turns>0);
    assert(turns<4);

    //
    // Do we flip edges
    //
    flip_edges = (turns != 2) && (('L' == face) || ('R' == face));

    //
    // How to update orientations
    //
    if (2==turns || 'U' == face || 'D' == face) {
        AtoBrot = 0;
        BtoCrot = 0;
    } else {
        AtoBrot = 2;
        BtoCrot = 1;
    }
}

// *************************************************************

void rubik::rotate::xp_equals_y(int xp_lvl, int y_lvl,
        const std::vector <bool> &nochange, dd_edge &r) const
{
    assert(xp_lvl < 0);
    assert(y_lvl > 0);

    const unsigned u_y_lvl = unsigned(y_lvl);
    const unsigned u_x_lvl = unsigned(-xp_lvl);

    forest* F = r.getForest();
    unsigned size = F->getVariableSize(y_lvl);

    minterm_coll mtc(size, F);

    for (unsigned y=0; y<size; y++) {
        minterm &m = mtc.unused();
        for (unsigned k=1; k<=mtc.getNumVars(); k++) {
            if (nochange[k]) {
                // identity
                if (u_x_lvl == k) {
                    m.setVars(k, y, y);
                    continue;
                }
                if (u_y_lvl == k) {
                    m.setVars(k, y, y);
                    continue;
                }
                m.setVars(k, DONT_CARE, DONT_CHANGE);
            } else {
                // fully
                if (u_x_lvl == k) {
                    m.setVars(k, DONT_CARE, y);
                    continue;
                }
                if (u_y_lvl == k) {
                    m.setVars(k, y, DONT_CARE);
                    continue;
                }
                m.setVars(k, DONT_CARE, DONT_CARE);
            }
        } // for k
        m.setValue(true);
        mtc.pushUnused();
    }
    mtc.buildFunctionMax(false, r);
}

// *************************************************************

void rubik::rotate::xp_rotate_y(int xp_lvl, int y_lvl, int delta,
        const std::vector <bool> &nochange, dd_edge &r) const
{
    assert(xp_lvl < 0);
    assert(y_lvl > 0);

    const unsigned u_y_lvl = unsigned(y_lvl);
    const unsigned u_x_lvl = unsigned(-xp_lvl);

    forest* F = r.getForest();
    unsigned size = F->getVariableSize(y_lvl);
    assert(3==size);

    minterm_coll mtc(size, F);

    for (unsigned y=0; y<size; y++) {
        minterm &m = mtc.unused();
        for (unsigned k=1; k<=mtc.getNumVars(); k++) {
            if (u_x_lvl == k) {
                m.setVars(k, DONT_CARE, reorient(y, delta));
                continue;
            } // u_x_lvl == k

            if (u_y_lvl == k) {
                m.setVars(k, y, DONT_CARE);
                continue;
            }

            if (nochange[k]) {
                m.setVars(k, DONT_CARE, DONT_CHANGE);
            } else {
                m.setVars(k, DONT_CARE, DONT_CARE);
            }
        } // for k
        m.setValue(true);
        mtc.pushUnused();
    }
    mtc.buildFunctionMax(false, r);
}

// *************************************************************

void rubik::rotate::xp_flip_y(int xp_lvl, int y_lvl,
        const std::vector <bool> &nochange, dd_edge &r) const
{
    assert(xp_lvl < 0);
    assert(y_lvl > 0);

    const unsigned u_y_lvl = unsigned(y_lvl);
    const unsigned u_x_lvl = unsigned(-xp_lvl);

    forest* F = r.getForest();
    unsigned size = F->getVariableSize(y_lvl);
    assert(2==size);

    minterm_coll mtc(size, F);

    for (unsigned y=0; y<size; y++) {
        minterm &m = mtc.unused();
        for (unsigned k=1; k<=mtc.getNumVars(); k++) {
            if (u_x_lvl == k) {
                m.setVars(k, DONT_CARE, flip(y) );
                continue;
            } // u_x_lvl == k

            if (u_y_lvl == k) {
                m.setVars(k, y, DONT_CARE);
                continue;
            }

            if (nochange[k]) {
                m.setVars(k, DONT_CARE, DONT_CHANGE);
            } else {
                m.setVars(k, DONT_CARE, DONT_CARE);
            }
        } // for k
        m.setValue(true);
        mtc.pushUnused();
    }
    mtc.buildFunctionMax(false, r);
}

// ******************************************************************
// *                                                                *
// *                   rubik::pos_rotate  methods                   *
// *                                                                *
// ******************************************************************

rubik::pos_rotate::pos_rotate(const char* name, char face, int turns,
        const std::vector <int> &ord) : rotate(name, face, turns, ord)
{
    //
    // Set the pieces to be rotated for 1 turn
    //
    switch (face) {
        case 'U':
            // corner pieces
            cpA = order[var_UFL_piece];
            cpB = order[var_ULB_piece];
            cpC = order[var_UBR_piece];
            cpD = order[var_URF_piece];
            // corner orientations
            coA = order[var_UFL_orient];
            coB = order[var_ULB_orient];
            coC = order[var_UBR_orient];
            coD = order[var_URF_orient];
            // edge pieces
            epA = order[var_UL_piece];
            epB = order[var_UB_piece];
            epC = order[var_UR_piece];
            epD = order[var_UF_piece];
            // edge orientations
            eoA = order[var_UL_orient];
            eoB = order[var_UB_orient];
            eoC = order[var_UR_orient];
            eoD = order[var_UF_orient];
            break;

        case 'D':
            // corner pieces
            cpA = order[var_DLF_piece];
            cpB = order[var_DFR_piece];
            cpC = order[var_DRB_piece];
            cpD = order[var_DBL_piece];
            // corner orientations
            coA = order[var_DLF_orient];
            coB = order[var_DFR_orient];
            coC = order[var_DRB_orient];
            coD = order[var_DBL_orient];
            // edge pieces
            epA = order[var_DL_piece];
            epB = order[var_DF_piece];
            epC = order[var_DR_piece];
            epD = order[var_DB_piece];
            // edge orientations
            eoA = order[var_DL_orient];
            eoB = order[var_DF_orient];
            eoC = order[var_DR_orient];
            eoD = order[var_DB_orient];
            break;

        case 'R':
            // corner pieces
            cpA = order[var_URF_piece];
            cpB = order[var_UBR_piece];
            cpC = order[var_DRB_piece];
            cpD = order[var_DFR_piece];
            // corner orientations
            coA = order[var_URF_orient];
            coB = order[var_UBR_orient];
            coC = order[var_DRB_orient];
            coD = order[var_DFR_orient];
            // edge pieces
            epA = order[var_UR_piece];
            epB = order[var_RB_piece];
            epC = order[var_DR_piece];
            epD = order[var_RF_piece];
            // edge orientations
            eoA = order[var_UR_orient];
            eoB = order[var_RB_orient];
            eoC = order[var_DR_orient];
            eoD = order[var_RF_orient];
            break;

        case 'L':
            // corner pieces
            cpA = order[var_ULB_piece];
            cpB = order[var_UFL_piece];
            cpC = order[var_DLF_piece];
            cpD = order[var_DBL_piece];
            // corner orientations
            coA = order[var_ULB_orient];
            coB = order[var_UFL_orient];
            coC = order[var_DLF_orient];
            coD = order[var_DBL_orient];
            // edge pieces
            epA = order[var_LB_piece];
            epB = order[var_UL_piece];
            epC = order[var_LF_piece];
            epD = order[var_DL_piece];
            // edge orientations
            eoA = order[var_LB_orient];
            eoB = order[var_UL_orient];
            eoC = order[var_LF_orient];
            eoD = order[var_DL_orient];
            break;

        case 'F':
            // corner pieces
            cpA = order[var_UFL_piece];
            cpB = order[var_URF_piece];
            cpC = order[var_DFR_piece];
            cpD = order[var_DLF_piece];
            // corner orientations
            coA = order[var_UFL_orient];
            coB = order[var_URF_orient];
            coC = order[var_DFR_orient];
            coD = order[var_DLF_orient];
            // edge pieces
            epA = order[var_LF_piece];
            epB = order[var_UF_piece];
            epC = order[var_RF_piece];
            epD = order[var_DF_piece];
            // edge orientations
            eoA = order[var_LF_orient];
            eoB = order[var_UF_orient];
            eoC = order[var_RF_orient];
            eoD = order[var_DF_orient];
            break;

        case 'B':
            // corner pieces
            cpA = order[var_UBR_piece];
            cpB = order[var_ULB_piece];
            cpC = order[var_DBL_piece];
            cpD = order[var_DRB_piece];
            // corner orientations
            coA = order[var_UBR_orient];
            coB = order[var_ULB_orient];
            coC = order[var_DBL_orient];
            coD = order[var_DRB_orient];
            // edge pieces
            epA = order[var_UB_piece];
            epB = order[var_LB_piece];
            epC = order[var_DB_piece];
            epD = order[var_RB_piece];
            // edge orientations
            eoA = order[var_UB_orient];
            eoB = order[var_LB_orient];
            eoC = order[var_DB_orient];
            eoD = order[var_RB_orient];
            break;

        default:
            assert(false);
    }

    //
    // How to update vars
    //
    ncpA = cpA; ncpB = cpB; ncpC = cpC; ncpD = cpD;
    ncoA = coA; ncoB = coB; ncoC = coC; ncoD = coD;
    nepA = epA; nepB = epB; nepC = epC; nepD = epD;
    neoA = eoA; neoB = eoB; neoC = eoC; neoD = eoD;
    for (int t=0; t<turns; t++) {
        rotate_left(ncpA, ncpB, ncpC, ncpD);
        rotate_left(ncoA, ncoB, ncoC, ncoD);
        rotate_left(nepA, nepB, nepC, nepD);
        rotate_left(neoA, neoB, neoC, neoD);
    }
}

// *************************************************************

bool rubik::pos_rotate::fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &next)
{
    next.setFrom(curr);
    //
    // Corner pieces
    //
    if (cpA && cpB && cpC && cpD) {
        next.setVar(ncpA, curr.getVar(cpA));
        next.setVar(ncpB, curr.getVar(cpB));
        next.setVar(ncpC, curr.getVar(cpC));
        next.setVar(ncpD, curr.getVar(cpD));
    }
    //
    // Corner orientations
    //
    if (coA && coB && coC && coD) {
        next.setVar(ncoA, reorient(curr.getVar(coA), AtoBrot));
        next.setVar(ncoB, reorient(curr.getVar(coB), BtoCrot));
        next.setVar(ncoC, reorient(curr.getVar(coC), AtoBrot));
        next.setVar(ncoD, reorient(curr.getVar(coD), BtoCrot));
    }
    //
    // Edge pieces
    //
    if (epA && epB && epC && epD) {
        next.setVar(nepA, curr.getVar(epA));
        next.setVar(nepB, curr.getVar(epB));
        next.setVar(nepC, curr.getVar(epC));
        next.setVar(nepD, curr.getVar(epD));
    }
    //
    // Edge orientations
    //
    if (eoA && eoB && eoC && eoD) {
        next.setVar(neoA, flip(curr.getVar(eoA)));
        next.setVar(neoB, flip(curr.getVar(eoB)));
        next.setVar(neoC, flip(curr.getVar(eoC)));
        next.setVar(neoD, flip(curr.getVar(eoD)));
    }
    return true;
}

// *************************************************************

bool rubik::pos_rotate::build_nsf(MEDDLY::dd_edge &R)
{
    //
    // build don't change set
    //
    std::vector <bool> identity(41);
    for (unsigned i=0; i<identity.size(); i++) {
        identity[i] = true;
    }
    identity[cpA] = false;
    identity[cpB] = false;
    identity[cpC] = false;
    identity[cpD] = false;
    identity[coA] = false;
    identity[coB] = false;
    identity[coC] = false;
    identity[coD] = false;
    identity[epA] = false;
    identity[epB] = false;
    identity[epC] = false;
    identity[epD] = false;
    identity[eoA] = false;
    identity[eoB] = false;
    identity[eoC] = false;
    identity[eoD] = false;

#ifdef DEBUG_EVENTS
    //
    // Show the variables that are affected
    //
    std::cout << "\nbuilding nsf for event " << get_name() << "\n";
    std::cout << "non-identity variables:\n";
    MEDDLY::domain* d = R.getForest()->getDomain();
    for (unsigned i=identity.size()-1; i; --i) {
        if (identity[i]) continue;
        MEDDLY::variable* v = d->getVar(i);
        assert(v);
        std::cout << "    " << v->getName() << " (lvl " << i << ")\n";
    }

#endif

    //
    // Build portions of the relation, AND them together
    //
    dd_edge r(R);
    R.getForest()->createConstant(true, R);

    if (cpA && cpB && cpC && cpD)
    {
        xp_equals_y(-ncpA, cpA, identity, r);
        R *= r;
        xp_equals_y(-ncpB, cpB, identity, r);
        R *= r;
        xp_equals_y(-ncpC, cpC, identity, r);
        R *= r;
        xp_equals_y(-ncpD, cpD, identity, r);
        R *= r;
    }

    if (coA && coB && coC && coD)
    {
        xp_rotate_y(-ncoA, coA, AtoBrot, identity, r);
        R *= r;
        xp_rotate_y(-ncoB, coB, BtoCrot, identity, r);
        R *= r;
        xp_rotate_y(-ncoC, coC, AtoBrot, identity, r);
        R *= r;
        xp_rotate_y(-ncoD, coD, BtoCrot, identity, r);
        R *= r;
    }

    if (epA && epB && epC && epD)
    {
        xp_equals_y(-nepA, epA, identity, r);
        R *= r;
        xp_equals_y(-nepB, epB, identity, r);
        R *= r;
        xp_equals_y(-nepC, epC, identity, r);
        R *= r;
        xp_equals_y(-nepD, epD, identity, r);
        R *= r;
    }

    if (eoA && eoB && eoC && eoD)
    {
        xp_flip_y(-neoA, eoA, identity, r);
        R *= r;
        xp_flip_y(-neoB, eoB, identity, r);
        R *= r;
        xp_flip_y(-neoC, eoC, identity, r);
        R *= r;
        xp_flip_y(-neoD, eoD, identity, r);
        R *= r;
    }

    return true;
}

// ******************************************************************
// *                                                                *
// *                  rubik::piece_rotate  methods                  *
// *                                                                *
// ******************************************************************

rubik::piece_rotate::piece_rotate(const char* name, char face, int turns,
        const std::vector <int> &ord) : rotate(name, face, turns, ord)
{
    //
    // Set the positions to update for 1 turn
    //
    switch (face) {
        case 'U':
            // corner pieces
            cpA = UFL_value;
            cpB = ULB_value;
            cpC = UBR_value;
            cpD = URF_value;
            // edge pieces
            epA = UL_value;
            epB = UB_value;
            epC = UR_value;
            epD = UF_value;
            break;

        case 'D':
            // corner pieces
            cpA = DLF_value;
            cpB = DFR_value;
            cpC = DRB_value;
            cpD = DBL_value;
            // edge pieces
            epA = DL_value;
            epB = DF_value;
            epC = DR_value;
            epD = DB_value;
            break;

        case 'R':
            // corner pieces
            cpA = URF_value;
            cpB = UBR_value;
            cpC = DRB_value;
            cpD = DFR_value;
            // edge pieces
            epA = UR_value;
            epB = RB_value;
            epC = DR_value;
            epD = RF_value;
            break;

        case 'L':
            // corner pieces
            cpA = ULB_value;
            cpB = UFL_value;
            cpC = DLF_value;
            cpD = DBL_value;
            // edge pieces
            epA = LB_value;
            epB = UL_value;
            epC = LF_value;
            epD = DL_value;
            break;

        case 'F':
            // corner pieces
            cpA = UFL_value;
            cpB = URF_value;
            cpC = DFR_value;
            cpD = DLF_value;
            // edge pieces
            epA = LF_value;
            epB = UF_value;
            epC = RF_value;
            epD = DF_value;
            break;

        case 'B':
            // corner pieces
            cpA = UBR_value;
            cpB = ULB_value;
            cpC = DBL_value;
            cpD = DRB_value;
            // edge pieces
            epA = UB_value;
            epB = LB_value;
            epC = DB_value;
            epD = RB_value;
            break;

        default:
            assert(false);
    }
    //
    // How to update vars
    //
    ncpA = cpA; ncpB = cpB; ncpC = cpC; ncpD = cpD;
    nepA = epA; nepB = epB; nepC = epC; nepD = epD;
    for (int t=0; t<turns; t++) {
        rotate_left(ncpA, ncpB, ncpC, ncpD);
        rotate_left(nepA, nepB, nepC, nepD);
    }
}

// *************************************************************

bool rubik::piece_rotate::fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &next)
{
    next.setFrom(curr);
    //
    // Move corner pieces and adjust orientations
    //
    for (unsigned i=0; i<8; i++) {
        const int pi = order[i];
        const int oi = order[20+i];
        if (pi) {
            if (curr.getVar(pi) == cpA) {
                next.setVar(pi, ncpA);
                if (oi) {
                    next.setVar(oi, reorient(curr.getVar(oi), AtoBrot));
                }
            }
            if (curr.getVar(pi) == cpB) {
                next.setVar(pi, ncpB);
                if (oi) {
                    next.setVar(oi, reorient(curr.getVar(oi), BtoCrot));
                }
            }
            if (curr.getVar(pi) == cpC) {
                next.setVar(pi, ncpC);
                if (oi) {
                    next.setVar(oi, reorient(curr.getVar(oi), AtoBrot));
                }
            }
            if (curr.getVar(pi) == cpD) {
                next.setVar(pi, ncpD);
                if (oi) {
                    next.setVar(oi, reorient(curr.getVar(oi), BtoCrot));
                }
            }
        }
    }
    //
    // Move and flip edge pieces
    //
    for (unsigned i=8; i<20; i++) {
        const int pi = order[i];
        const int oi = order[20+i];
        if (pi) {
            if (curr.getVar(pi) == epA) {
                next.setVar(pi, nepA);
                if (oi) {
                    next.setVar(oi, flip(curr.getVar(oi)));
                }
            }
            if (curr.getVar(pi) == epB) {
                next.setVar(pi, nepB);
                if (oi) {
                    next.setVar(oi, flip(curr.getVar(oi)));
                }
            }
            if (curr.getVar(pi) == epC) {
                next.setVar(pi, nepC);
                if (oi) {
                    next.setVar(oi, flip(curr.getVar(oi)));
                }
            }
            if (curr.getVar(pi) == epD) {
                next.setVar(pi, nepD);
                if (oi) {
                    next.setVar(oi, flip(curr.getVar(oi)));
                }
            }
        }
    }
    return true;
}

// *************************************************************

bool rubik::piece_rotate::build_nsf(MEDDLY::dd_edge &R)
{
    using namespace MEDDLY;

    forest* mxd = R.getForest();
    if (!mxd) return false;

    //
    // For each level, what type of variable is it?
    //
    std::vector <char> levtype(1+order.size());
    for (unsigned i=0; i<8; i++) {
        const int pi = order[i];
        const int oi = order[20+i];
        assert(0==oi || oi == pi-1 );
        levtype[pi] = 'C';
        levtype[oi] = 'c';
    }
    for (unsigned i=8; i<20; i++) {
        const int pi = order[i];
        const int oi = order[20+i];
        assert(0==oi || oi == pi-1 );
        levtype[pi] = 'E';
        levtype[oi] = 'e';
    }

#ifdef DEBUG_EVENTS
    MEDDLY::ostream_output out(std::cout);
    out << "Building event " << get_name() << "\n";
#endif

    // main root node
    node_handle root = mxd->handleForValue(true);
    // root node for changing orientation A to B
    node_handle rotab = root;
    // root node for changing orientation B to C
    node_handle rotbc = root;

    // unprimed level node
    unpacked_node* Uun = nullptr;
    // primed level node
    unpacked_node* Upr = nullptr;

    // down edge
    edge_value ev;
    //
    node_handle dn;

    for (int k=1; k<=int(mxd->getNumVariables()); k++) {
#ifdef DEBUG_EVENTS
        out << "    Level " << k << " type " << levtype[k] << "\n";
#endif
        if ('C' == levtype[k]) {
            // corner piece
            Uun = unpacked_node::newWritable(mxd, k, FULL_ONLY);
            for (int i=0; i<int(Uun->getSize()); i++) {
                // values that change
                if (i == cpA) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, ncpA, mxd->linkNode(rotab));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                if (i == cpB) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, ncpB, mxd->linkNode(rotbc));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                if (i == cpC) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, ncpC, mxd->linkNode(rotab));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                if (i == cpD) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, ncpD, mxd->linkNode(rotbc));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                // values that don't change
                Uun->setFull(i, mxd->linkNode(root));
            }
            mxd->createReducedNode(Uun, ev, dn);
            assert(ev.isVoid());

            mxd->unlinkNode(root);
            mxd->unlinkNode(rotab);
            mxd->unlinkNode(rotbc);

            root = dn;
            rotab = mxd->linkNode(root);
            rotbc = mxd->linkNode(root);
            continue;
            // done corner piece
        }
        if ('E' == levtype[k]) {
            // edge piece
            Uun = unpacked_node::newWritable(mxd, k, FULL_ONLY);
            for (int i=0; i<int(Uun->getSize()); i++) {
                // values that change
                if (i == epA) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, nepA, mxd->linkNode(rotab));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                if (i == epB) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, nepB, mxd->linkNode(rotbc));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                if (i == epC) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, nepC, mxd->linkNode(rotab));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                if (i == epD) {
                    Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                    Upr->setSparse(0, nepD, mxd->linkNode(rotbc));
                    mxd->createReducedNode(Upr, ev, dn);
                    assert(ev.isVoid());
                    Uun->setFull(i, dn);
                    continue;
                }
                // values that don't change
                Uun->setFull(i, mxd->linkNode(root));
            }
            mxd->createReducedNode(Uun, ev, dn);
            assert(ev.isVoid());

            mxd->unlinkNode(root);
            mxd->unlinkNode(rotab);
            mxd->unlinkNode(rotbc);

            root = dn;
            rotab = mxd->linkNode(root);
            rotbc = mxd->linkNode(root);
            continue;
            // done edge piece
        }
        if ('c' == levtype[k]) {
            // corner orientation
            if (0==AtoBrot && 0==BtoCrot) continue;

            // make the AtoB rotation
            Uun = unpacked_node::newWritable(mxd, k, FULL_ONLY);
            for (int i=0; i<3; i++) {
                Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                Upr->setSparse(0, (i+AtoBrot)%3, mxd->linkNode(root));
                mxd->createReducedNode(Upr, ev, dn);
                assert(ev.isVoid());
                Uun->setFull(i, dn);
            }
            mxd->createReducedNode(Uun, ev, dn);
            assert(ev.isVoid());
            mxd->unlinkNode(rotab);
            rotab = dn;

            // make the BtoC rotation
            Uun = unpacked_node::newWritable(mxd, k, FULL_ONLY);
            for (int i=0; i<3; i++) {
                Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                Upr->setSparse(0, (i+BtoCrot)%3, mxd->linkNode(root));
                mxd->createReducedNode(Upr, ev, dn);
                assert(ev.isVoid());
                Uun->setFull(i, dn);
            }
            mxd->createReducedNode(Uun, ev, dn);
            assert(ev.isVoid());
            mxd->unlinkNode(rotbc);
            rotbc = dn;

            // done corner orientation
            continue;
        }
        if ('e' == levtype[k]) {
            // edge orientation
            if (!flip_edges) continue;

            Uun = unpacked_node::newWritable(mxd, k, FULL_ONLY);
            for (int i=0; i<2; i++) {
                Upr = unpacked_node::newWritable(mxd, -k, 1, SPARSE_ONLY);
                Upr->setSparse(0, 1-i, mxd->linkNode(root));
                mxd->createReducedNode(Upr, ev, dn);
                assert(ev.isVoid());
                Uun->setFull(i, dn);
            }
            mxd->createReducedNode(Uun, ev, dn);
            assert(ev.isVoid());

            // don't change root

            mxd->unlinkNode(rotab);
            mxd->unlinkNode(rotbc);
            rotab = dn;
            rotbc = mxd->linkNode(dn);
            continue;
            // done edge orientation
        }
        assert(0);
    }
    mxd->unlinkNode(rotab);
    mxd->unlinkNode(rotbc);
    R.set(root);
    return true;
}

// ******************************************************************
// *                                                                *
// *                         rubik  methods                         *
// *                                                                *
// ******************************************************************

rubik::rubik() : varorder(40)
{
    size = '3';
    for_each_pos_what_cubie = false;
    encode = 'b';

    rot1 = rot2 = rot3 = false;
    rotA = true;

    // use sat2
    set_gen_method('2');
}

// *************************************************************

bool rubik::process_arg(unsigned &i, const char** argv)
{
    if (rsgen_model::process_arg(i, argv)) return true;

    if ('-' != argv[i][0]) return false;

    if (0==strcmp("-2", argv[i])) {
        size = '2';
        ++i;
        return true;
    }
    if (0==strcmp("-3", argv[i])) {
        size = '3';
        ++i;
        return true;
    }

    if (0==strcmp("-pos", argv[i])) {
        for_each_pos_what_cubie = true;
        ++i;
        return true;
    }
    if (0==strcmp("-piece", argv[i])) {
        for_each_pos_what_cubie = false;
        ++i;
        return true;
    }

    if (0==strcmp("-encodeP", argv[i])) {
        encode = 'p';
        ++i;
        return true;
    }
    if (0==strcmp("-encodeO", argv[i])) {
        encode = 'o';
        ++i;
        return true;
    }
    if (0==strcmp("-encodeB", argv[i])) {
        encode = 'b';
        ++i;
        return true;
    }

    if (0==strcmp("-rot1", argv[i])) {
        rotA = false;
        rot1 = true;
        ++i;
        return true;
    }
    if (0==strcmp("-rot2", argv[i])) {
        rotA = false;
        rot2 = true;
        ++i;
        return true;
    }
    if (0==strcmp("-rot3", argv[i])) {
        rotA = false;
        rot3 = true;
        ++i;
        return true;
    }
    if (0==strcmp("-rotA", argv[i])) {
        rotA = true;
        ++i;
        return true;
    }


    // tbd
    return false;
}

// *************************************************************

void rubik::show_usage(std::ostream &out, const char* arg0)
{
    using namespace HELP;

    show_synopsis(out, arg0, "[options]");

    show_description(out, "MODEL DESCRIPTION", "Model of Rubik's cube. Default is the 3x3x3 cube. There are options to limit moves, limit the cube state, and set the type of encoding used.");

    show_section(out, "MODEL ADJUSTMENTS");
    show_switch(out, "-2", "Model a 2x2x2 cube", '2' == size);
    show_switch(out, "-3", "Model a 3x3x3 cube", '3' == size);
    out << "\n";
    show_switch(out, "-pos", "System state is, for each position, which piece is there, and how is it oriented", for_each_pos_what_cubie);
    show_switch(out, "-piece", "System state is, for each piece, where is it, and how is it oriented", !for_each_pos_what_cubie);
    out << "\n";
    show_switch(out, "-encodeP", "Encode pieces only; no orientations", 'p'==encode);
    show_switch(out, "-encodeO", "Encode orientations only (requires -pos encoding); no piece information", 'o'==encode);
    show_switch(out, "-encodeB", "Encode pieces and orientations", 'b'==encode);

    out << "\n";
    show_switch(out, "-rot1", "Allow clockwise rotations");
    show_switch(out, "-rot2", "Allow flip rotations");
    show_switch(out, "-rot3", "Allow counter clockwise rotations");
    show_switch(out, "-rotA", "Allow all rotations (default)");

    // tbd - switches for turning off events

    // tbd - switches for different variable orders?


    rsgen_model::show_usage(out, nullptr);
}

// *************************************************************

inline void makevar(MEDDLY::variable** A, unsigned i, const char* name, int b)
{
    assert(i<40);
    assert(nullptr == A[i]);
    A[i] = new MEDDLY::variable(b, name);
}

bool rubik::build_model(MEDDLY::output &out)
{
    if (('o' == encode) && !for_each_pos_what_cubie) {
        out << "Invalid option combination: -encodeO can't go with -piece\n";
        return false;
    }

    out << "Initializing " << size << 'x' << size << "x" << size << " model\n";
    if (for_each_pos_what_cubie) {
        out << "State is: for each position, which piece is there, and how is it oriented\n";
    } else {
        out << "State is: for each piece, where is it, and how is it oriented\n";
    }

    //
    // Make all variables we need
    //
    MEDDLY::variable* allvars[40];
    for (unsigned i=0; i<40; i++) {
        allvars[i] = nullptr;
    }
    if (encode_piece()) {
        // corner pieces
        for (unsigned i=0; i<8; i++) {
            makevar(allvars, i, var_names[i], 8);
        }
        if ('3' == size) {
            // edge pieces
            for (unsigned i=8; i<20; i++) {
                makevar(allvars, i, var_names[i], 12);
            }
        }
    } // encode pieces
    if (encode_orientation()) {
        // corner orientations
        for (unsigned i=20; i<28; i++) {
            makevar(allvars, i, var_names[i], 3);
        }
        if ('3' == size) {
            // edge orientations
            for (unsigned i=28; i<40; i++) {
                makevar(allvars, i, var_names[i], 2);   // or 3?
            }
        }
    } // encode orientations

    //
    // Put the variables in order.
    // Note that there may be "holes" due to unused variables.
    //
    std::vector <MEDDLY::variable*> allordered(41);
    for (unsigned i=0; i<41; i++) {
        allordered[i] = nullptr;
    }
    for (unsigned i=0; i<40; i++) {
        const unsigned j = old_order[i];
        assert(j>0);
        assert(j<41);
        assert(nullptr == allordered[j]);
        allordered[j] = allvars[i];
    }

    //
    // Now, go through and remove any holes
    //
    unsigned nv = 0;
    for (unsigned i=1; i<41; i++) {
        if (allordered[i]) {
            ++nv;
        }
    }
    MEDDLY::variable** dvars = new MEDDLY::variable* [nv+1];
    dvars[0] = nullptr;
    unsigned j = 0;
    for (unsigned i=1; i<41; i++) {
        if (allordered[i]) {
            ++j;
            assert(j<=nv);
            dvars[j] = allordered[i];
        }
    }

    //
    // Ready to build the domain
    //
    out << "Using variable order: [top";
    for (j=nv; j; j--) {
        assert(dvars[j]);
        out << ", " << dvars[j]->getName();
    }
    out << "]\n";
    set_domain(MEDDLY::domain::create(dvars, nv));

    //
    // Build global variable name to level ordering
    // which is used by events
    //
    for (unsigned i=0; i<40; i++) {
        // find allvars[i] in dvars
        varorder[i] = 0;
        for (unsigned j=1; j<=nv; j++) {
            if (dvars[j] == allvars[i]) {
                varorder[i] = j;
                break;
            }
        }
    }
    /*
    out << "varorder [";
    for (unsigned i=0; i<40; i++) {
        if (i) out << ", ";
        out << varorder[i];
    }
    out << "]\n";
    */

    if (rotA) {
        rot1 = rot2 = rot3 = true;
    }

#ifdef TEST_EVENTS

    MEDDLY::minterm_coll mtc(1, get_domain(), MEDDLY::SET);
    build_initial(mtc);


    event* U1 = rotate_event("U1", 'U', 1);
    event* U2 = rotate_event("U2", 'U', 2);
    event* U3 = rotate_event("U3", 'U', 3);

    event* F1 = rotate_event("F1", 'F', 1);
    event* F2 = rotate_event("F2", 'F', 2);
    event* F3 = rotate_event("F3", 'F', 3);

    event* R1 = rotate_event("R1", 'R', 1);
    event* R2 = rotate_event("R2", 'R', 2);
    event* R3 = rotate_event("R3", 'R', 3);

    event* D1 = rotate_event("D1", 'D', 1);
    event* D2 = rotate_event("D2", 'D', 2);
    event* D3 = rotate_event("D3", 'D', 3);

    event* B1 = rotate_event("B1", 'B', 1);
    event* B2 = rotate_event("B2", 'B', 2);
    event* B3 = rotate_event("B3", 'B', 3);

    event* L1 = rotate_event("L1", 'L', 1);
    event* L2 = rotate_event("L2", 'L', 2);
    event* L3 = rotate_event("L3", 'L', 3);

    check_event(out, U1, mtc.at(0));
    check_event(out, U2, mtc.at(0));
    check_event(out, U3, mtc.at(0));

    check_event(out, F1, mtc.at(0));
    check_event(out, F2, mtc.at(0));
    check_event(out, F3, mtc.at(0));

    check_event(out, R1, mtc.at(0));
    check_event(out, R2, mtc.at(0));
    check_event(out, R3, mtc.at(0));

    check_event(out, D1, mtc.at(0));
    check_event(out, D2, mtc.at(0));
    check_event(out, D3, mtc.at(0));

    check_event(out, B1, mtc.at(0));
    check_event(out, B2, mtc.at(0));
    check_event(out, B3, mtc.at(0));

    check_event(out, L1, mtc.at(0));
    check_event(out, L2, mtc.at(0));
    check_event(out, L3, mtc.at(0));

    return false;

#else
    add_event(rotate_event("U" , 'U', 1));
    add_event(rotate_event("U2", 'U', 2));
    add_event(rotate_event("U'", 'U', 3));

    add_event(rotate_event("F" , 'F', 1));
    add_event(rotate_event("F2", 'F', 2));
    add_event(rotate_event("F'", 'F', 3));

    add_event(rotate_event("R" , 'R', 1));
    add_event(rotate_event("R2", 'R', 2));
    add_event(rotate_event("R'", 'R', 3));

    if ('3' == size) {
        add_event(rotate_event("D" , 'D', 1));
        add_event(rotate_event("D2", 'D', 2));
        add_event(rotate_event("D'", 'D', 3));

        add_event(rotate_event("B" , 'B', 1));
        add_event(rotate_event("B2", 'B', 2));
        add_event(rotate_event("B'", 'B', 3));

        add_event(rotate_event("L" , 'L', 1));
        add_event(rotate_event("L2", 'L', 2));
        add_event(rotate_event("L'", 'L', 3));
    }

    const std::vector <event*> &elist = get_events();

    out << "Model events: ";
    for (unsigned i=0; i<elist.size(); i++) {
        if (i) out << ", ";
        out << elist[i]->get_name();
    }
    out << "\n";
    out.flush();

    return true;
#endif
}

// *************************************************************

void rubik::build_initial(MEDDLY::minterm_coll &init)
{
    //
    // Assumes:
    // first 8 variables are the corner cubes
    // next 12 variables are the edge pieces
    // next 8 variables are corner orientations
    // last 12 variables are the edge orientations
    //
    unsigned i;
    for (i=0; i<8; i++) {
        const int j = varorder[i];
        if (j) init.unused().setVar(j, i);
    }
    for (i=0; i<12; i++) {
        const int j = varorder[8+i];
        if (j) init.unused().setVar(j, i);
    }
    for (i=0; i<20; i++) {
        const int j = varorder[20+i];
        if (j) init.unused().setVar(j, 0);
    }

    // testing
/*
    for (i=0; i<8; i++) {
        const int j = varorder[20+i];
        if (j) init.unused().setVar(j, 2);
    }
    for (i=0; i<12; i++) {
        const int j = varorder[28+i];
        if (j) init.unused().setVar(j, 1);
    }
*/
    init.pushUnused();
}

// *************************************************************

void rubik::show_state(MEDDLY::output &out, const MEDDLY::minterm &mt) const
{
    //
    // 3x3x3 face array
    //
    // First 9 are the UP face
    // Next 9 are the LEFT face
    // Next 9 are the FRONT face
    // Next 9 are the RIGHT face
    // Next 9 are the BACK face
    // Last 9 are the DOWN face
    //
    std::vector <char> tiles(54);

    //
    // Clear out everything and set centers
    //
    for (unsigned i=0; i<54; i++) tiles[i] = ' ';
    tiles[ 4] = 'U';
    tiles[13] = 'L';
    tiles[22] = 'F';
    tiles[31] = 'R';
    tiles[40] = 'B';
    tiles[49] = 'D';

    //
    // Convert state to tiles
    //

    if (for_each_pos_what_cubie) {
        //
        // Set corner tiles
        //
        for (unsigned i=0; i<8; i++) {
            int piece = (varorder[i]) ? mt.getVar(varorder[i]) : -1;
            int orient = (varorder[20+i]) ? mt.getVar(varorder[20+i]) : -1;

            if (piece>=0 && orient>=0) {
                tiles.at(tile_pos[i][0]) = var_names[piece][ (0+orient)%3 ];
                tiles.at(tile_pos[i][1]) = var_names[piece][ (1+orient)%3 ];
                tiles.at(tile_pos[i][2]) = var_names[piece][ (2+orient)%3 ];
                continue;
            }
            if (piece>=0) {
                tiles.at(tile_pos[i][0]) = '0' + piece;
                tiles.at(tile_pos[i][1]) = '0' + piece;
                tiles.at(tile_pos[i][2]) = '0' + piece;
            }
            if (orient>=0) {
                tiles.at(tile_pos[i][orient]) = '*';
            }
        }
        //
        // Set edge tiles
        //
        for (unsigned i=8; i<20; i++) {
            int piece = (varorder[i]) ? mt.getVar(varorder[i]) : -1;
            int orient = (varorder[20+i]) ? mt.getVar(varorder[20+i]) : -1;

            if (piece>=0 && orient>=0) {
                piece += 8;
                tiles.at(tile_pos[i][0]) = var_names[piece][ (0+orient)%2 ];
                tiles.at(tile_pos[i][1]) = var_names[piece][ (1+orient)%2 ];
                continue;
            }
            if (piece>=0) {
                tiles.at(tile_pos[i][0]) = 'z' - piece;
                tiles.at(tile_pos[i][1]) = 'z' - piece;
            }
            if (orient>=0) {
                tiles.at(tile_pos[i][orient]) = '*';
            }
        }
    } else {
        //
        // Set corner tiles
        //
        for (unsigned i=0; i<8; i++) {
            if (varorder[i]) {
                const int pos = mt.getVar(varorder[i]);
                const int orient = varorder[20+i]
                                    ? mt.getVar(varorder[20+i]) : -1;

                if (orient>=0) {
                    tiles.at(tile_pos[pos][0]) = var_names[i][ (0+orient)% 3 ];
                    tiles.at(tile_pos[pos][1]) = var_names[i][ (1+orient)% 3 ];
                    tiles.at(tile_pos[pos][2]) = var_names[i][ (2+orient)% 3 ];
                } else {
                    tiles.at(tile_pos[pos][0]) = '0' + i;
                    tiles.at(tile_pos[pos][1]) = '0' + i;
                    tiles.at(tile_pos[pos][2]) = '0' + i;
                }
            }
        }
        //
        // Set edge tiles
        //
        for (unsigned i=8; i<20; i++) {
            if (varorder[i]) {
                const int pos = mt.getVar(varorder[i]);
                const int orient = varorder[20+i]
                                    ? mt.getVar(varorder[20+i]) : -1;

                if (orient>=0) {
                    tiles.at(tile_pos[8+pos][0]) = var_names[i][ (0+orient)% 2 ];
                    tiles.at(tile_pos[8+pos][1]) = var_names[i][ (1+orient)% 2 ];
                } else {
                    tiles.at(tile_pos[8+pos][0]) = 'z' - i;
                    tiles.at(tile_pos[8+pos][1]) = 'z' - i;
                }
            }
        }
    }

    //
    // Display the tiles
    //

    if (size=='2') {
        out << "        +-------+\n";
        out << "        | " << tiles[0] << " : " << tiles[2] << " |\n";
        out << "        | " << tiles[6] << " : " << tiles[8] << " |\n";
        out << "+-------+-------+-------+-------+\n";
        out << "|";
        for (int face=0; face<4; face++) {
            out << " " << tiles[ 9+face*9] << " : " << tiles[11+face*9] << " |";
        }
        out << "\n";
        out << "|";
        for (int face=0; face<4; face++) {
            out << " " << tiles[15+face*9] << " : " << tiles[17+face*9] << " |";
        }
        out << "\n";
        out << "+-------+-------+-------+-------+\n";
        out << "        | " << tiles[45] << " : " << tiles[47] << " |\n";
        out << "        | " << tiles[51] << " : " << tiles[53] << " |\n";
        out << "        +-------+\n";
    }

    if (size=='3') {
        out << "            +-----------+\n";
        for (int line=0; line<3; line++) {
            out << "            |";
            for (int col=0; col<3; col++) {
                if (col) out << ":";
                out << " " << tiles[col + line*3] << " ";
            }
            out << "|\n";
        }
        out << "+-----------+-----------+-----------+-----------+\n";
        for (int line=0; line<3; line++) {
            for (int face=0; face<4; face++) {
                out << "|";
                for (int col=0; col<3; col++) {
                    if (col) out << ":";
                    out << " " << tiles[9 + col + line*3 + face*9] << " ";
                }
            }
            out << "|\n";
        }
        out << "+-----------+-----------+-----------+-----------+\n";
        for (int line=0; line<3; line++) {
            out << "            |";
            for (int col=0; col<3; col++) {
                if (col) out << ":";
                out << " " << tiles[45 + col + line*3] << " ";
            }
            out << "|\n";
        }
        out << "            +-----------+\n";
    }
}

// *************************************************************

inline bool equals(const MEDDLY::minterm &a, const MEDDLY::minterm &b)
{
    if (a.getNumVars() != b.getNumVars()) return false;

    for (unsigned i=1; i<=a.getNumVars(); i++) {
        if (a.getVar(i) != b.getVar(i)) return false;
    }

    return true;
}

void rubik::check_event(MEDDLY::output &out, rsgen_model::event *e,
                const MEDDLY::minterm &from) const
{
    if (!e) return;
    out << "Checking event: " << e->get_name() << "\n";

    using namespace MEDDLY;
    //
    // Build forests
    //
    domain* D = get_domain();

    forest* Fset = forest::create(D, SET,
                range_type::BOOLEAN,
                edge_labeling::MULTI_TERMINAL
    );

    forest* Frel = forest::create(D, RELATION,
                range_type::BOOLEAN,
                edge_labeling::MULTI_TERMINAL
    );

    //
    // Symbolic firing
    //

    out << "Building initial";
    out.flush();
    dd_edge initial(Fset);
    from.buildFunction(false, initial);
    out << "\n";

#ifdef DEBUG_EVENTS
    initial.showGraph(out);
#endif

    out << "Building nsf";
    out.flush();
    dd_edge rel(Frel);
    e->build_nsf(rel);
    out << "\n";

#ifdef DEBUG_EVENTS
    rel.showRelation(out);
#endif

    out << "Symbolic firing";
    out.flush();
    dd_edge onestep(Fset);
    apply(POST_IMAGE, initial, rel, onestep);
    out << "\n";

    //
    // Explicit firing
    //
    out << "Explicit firing";
    out.flush();
    minterm to(Fset);
    e->fire(from, to);
    out << "\n";

    //
    // Display, and compare them
    //
    out << "From state ";
    from.show(out);
    out << "\n";
    show_state(out, from);

    out << "To   state ";
    to.show(out);
    out << "\n";
    show_state(out, to);

    out << "Symbolic:\n";
    int c = 0;
    for (dd_edge::iterator I=onestep.begin(); I; ++I) {
        out << "     state ";
        (*I).show(out);
        out << "\n";

        if (equals(to, *I)) {
            out << "Matches explicit!\n";
        } else {
            out << "Different from explicit\n";
            show_state(out, *I);
        }

        ++c;
    }
    if (c!=1) {
        out << "Expected 1 state, got " << c << "\n";
    }

    out << "Done testing " << e->get_name() << "\n";
    out.flush();

    //
    // Cleanup forests
    //
    forest::destroy(Frel);
    forest::destroy(Fset);
}

// ******************************************************************
// *                              main                              *
// ******************************************************************

int main(int argc, const char** argv)
{
    rubik R;

    unsigned nArgs = (unsigned)argc;
    unsigned i=1;

    while (i < nArgs) {
        if (!R.process_arg(i, argv)) {
            R.show_usage(std::cerr, argv[0]);
            return 1;
        }
    }

    try {
        MEDDLY::initialize();
        MEDDLY::ostream_output out(std::cout);

        if (!R.build_model(out)) {
            R.show_usage(std::cerr, argv[0]);
            return 1;
        }

        R.generate(out, true, true);

        MEDDLY::cleanup();
        return 0;
    }
    catch (MEDDLY::error e) {
        std::cerr   << "\nCaught meddly error '" << e.getName()
                    << "'\n    thrown in " << e.getFile()
                    << " line " << e.getLine() << "\n";
        return 1;
    }
    catch (const char* e) {
        std::cerr   << "\nCaught our own error: " << e << "\n";
        return 2;
    }
    std::cerr << "\nSome other error?\n";
    return 4;
}

