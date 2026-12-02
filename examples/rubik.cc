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

    We assume the cube is oriented with its center at
    the origin of an x,y,z coordinate system with
        Up face having +z normal vector (usually white)
        Down face having -z normal vector (usually yellow)
        Front face having +x normal vector (usually blue)
        Back face having -x normal vector (usually green)
        Right face having +y normal vector (usually orange)
        Left face having -y normal vector (usually red)
    The entire cube is never rotated or moved.

    We name positions and pieces the same way,
    with color pairs (for edge pieces) or color triples (for corners).
    For the triples, the order is given by the faces read off
    in x,y,z normal vector order, while the cube is oriented so that
    the piece is in the +x,+y,+z orthant.

    There are two parts of the state. One is, which pieces are where.
    The second is, the orientation of each piece.

    For which pieces are where, we consider two different encodings.
        * position based: for each position, which piece is there
        * piece based   : for each piece, where is it

    Orientations are x, y, z,
        indicating which vector is normal to the first color
        in the piece name.


    Corner pieces and solved orientations:
        ULF, z
        UFR, z
        URB, z
        UBL, z
        DLB, z
        DBR, z
        DRF, z
        DFL, z

    Edge pieces and solved orientations:
        UL, z
        UF, z
        UR, z
        UB, z
        RB, y
        RF, y
        LB, y
        LF, y
        DL, z
        DF, z
        DR, z
        DB, z

    Moves are named by the face name as looking directly at the face.
    Names are
        U, for clockwise rotation of Up face
        U', for counter clockwise rotation of Up face
        U2, for Up flip (2 clockwise or counter rotations)
    etc.

    Up rotations:
        cycle pieces appropriately in positions ULF, UFR, URB, UBL
        cycle pieces appropriately in positions UL, UF, UR, UB
        all orientations:
            x -> y
            y -> x
            z -> z
        (no change for U2)

    Right rotations:
        cycle pieces appropriately in positions UFR, URB, DBR, DRF
        cycle pieces appropriately in positions UR, RB, RF, DR
        all orientations:
            x -> z
            y -> y
            z -> x
        (no change for R2)

    Front rotations:
        cycle pieces appropriately in positions ULF, UFR, DRF, DFL
        cycle pieces appropriately in positions UF, RF, LF, DF
        all orientations:
            x -> x
            y -> z
            z -> y
        (no change for F2)

 */

#include "meddly/meddly.h"
#include "utils/rsgen_model.h"

#include <cassert>

using namespace MEDDLY;

/*
    Corner piece names
*/
/*
const unsigned ULF_piece = 0;
const unsigned UFR_piece = 1;
const unsigned URB_piece = 2;
const unsigned UBL_piece = 3;
const unsigned DLB_piece = 4;
const unsigned DBR_piece = 5;
const unsigned DRF_piece = 6;
const unsigned DFL_piece = 7;
*/

/*
    Edge piece names
*/
/*
const unsigned UL_piece = 0;
const unsigned UF_piece = 1;
const unsigned UR_piece = 2;
const unsigned UB_piece = 3;
const unsigned RB_piece = 4;
const unsigned RF_piece = 5;
const unsigned LB_piece = 6;
const unsigned LF_piece = 7;
const unsigned DL_piece = 8;
const unsigned DF_piece = 9;
const unsigned DR_piece = 10;
const unsigned DB_piece = 11;
*/

/*
    Variable names.
    The variable ordering array should map these to levels.
    A level of 0 means that variable is unused in the model
    (e.g., 2x2 cubes, or disabling features).
*/
const unsigned var_ULF_piece    = 0;
const unsigned var_UFR_piece    = 1;
const unsigned var_URB_piece    = 2;
const unsigned var_UBL_piece    = 3;
const unsigned var_DLB_piece    = 4;
const unsigned var_DBR_piece    = 5;
const unsigned var_DRF_piece    = 6;
const unsigned var_DFL_piece    = 7;
const unsigned var_UL_piece     = 8;
const unsigned var_UF_piece     = 9;
const unsigned var_UR_piece     = 10;
const unsigned var_UB_piece     = 11;
const unsigned var_RB_piece     = 12;
const unsigned var_RF_piece     = 13;
const unsigned var_LB_piece     = 14;
const unsigned var_LF_piece     = 15;
const unsigned var_DL_piece     = 16;
const unsigned var_DF_piece     = 17;
const unsigned var_DR_piece     = 18;
const unsigned var_DB_piece     = 19;
const unsigned var_ULF_orient   = 20;
const unsigned var_UFR_orient   = 21;
const unsigned var_URB_orient   = 22;
const unsigned var_UBL_orient   = 23;
const unsigned var_DLB_orient   = 24;
const unsigned var_DBR_orient   = 25;
const unsigned var_DRF_orient   = 26;
const unsigned var_DFL_orient   = 27;
const unsigned var_UL_orient    = 28;
const unsigned var_UF_orient    = 29;
const unsigned var_UR_orient    = 30;
const unsigned var_UB_orient    = 31;
const unsigned var_RB_orient    = 32;
const unsigned var_RF_orient    = 33;
const unsigned var_LB_orient    = 34;
const unsigned var_LF_orient    = 35;
const unsigned var_DL_orient    = 36;
const unsigned var_DF_orient    = 37;
const unsigned var_DR_orient    = 38;
const unsigned var_DB_orient    = 39;


//
// Which level does each variable (using global naming above) belong to
//
static const unsigned old_order[] = {
     6,     // ULF_piece
     4,     // UFR_piece
     2,     // URB_piece
     8,     // UBL_piece
    14,     // DLB_piece
    12,     // DBR_piece
    10,     // DRF_piece
    18,     // DFL_piece

    16,     // UL_piece
    22,     // UF_piece
    20,     // UR_piece
    24,     // UB_piece
    30,     // RB_piece
    28,     // RF_piece
    26,     // LB_piece
    32,     // LF_piece
    34,     // DL_piece
    36,     // DF_piece
    38,     // DR_piece
    40,     // DB_piece

     5,     // ULF_orient
     3,     // UFR_orient
     1,     // URB_orient
     7,     // UBL_orient
    13,     // DLB_orient
    11,     // DBR_orient
     9,     // DRF_orient
    17,     // DFL_orient

    15,     // UL_orient
    21,     // UF_orient
    19,     // UR_orient
    23,     // UB_orient
    29,     // RB_orient
    27,     // RF_orient
    25,     // LB_orient
    31,     // LF_orient
    33,     // DL_orient
    35,     // DF_orient
    37,     // DR_orient
    39,     // DB_orient
};


class rubik : public rsgen_model {
    public:
        /// Rotation event base class
        class rotate : public rsgen_model::event {
            protected:
                const std::vector <int> &order;
                char face;  // U, D, F, B, L, R
                int turns;  // 1: clockwise, 2: flip, 3: counter clockwise
                char face_axis; // 'x', 'y', or 'z'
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
                    Build a relation with x' = rotate(y).
                    Intended for changing piece orientations.
                        @param  xp_lvl      Level for x'
                        @param  y_lvl       Level for y
                        @param  nochange    If nochange[k] then assume
                                            x'_k = x_k; otherwise no
                                            constraints on x'_k or x_k.
                        @param  r           Edge to store the relation.
                */
                void xp_rotate_y(int xp_lvl, int y_lvl,
                        const std::vector <bool> &nochange, dd_edge &r) const;


                inline int reorient(int v) const {
                    switch (face_axis) {
                        case 'x':
                            return (0==v) ? 0 : 3-v;    // swap 2,3

                        case 'y':
                            return (1==v) ? 1 : 2-v;    // swap 0,2

                        case 'z':
                            return (2==v) ? 2 : 1-v;    // swap 0,1

                        default:
                            assert(false);
                    }
                }

        };  // class rotate

        /// Rotations for encoding: for each position, which piece is there
        class pos_rotate : public rotate {
                // 1 rotation will do A -> B -> C -> D -> A
                // 2 rotations will do A -> C -> A; B -> D -> B
                // 3 rotations will do A -> D -> C -> B -> A

                // Corner pieces (actual levels, or 0 if disabled)
                int cpA, cpB, cpC, cpD;
                // Corner orientations (actual levels, or 0 if disabled)
                int coA, coB, coC, coD;
                // Edge pieces (actual levels, or 0 if disabled)
                int epA, epB, epC, epD;
                // Edge orientations (actual levels, or 0 if disabled)
                int eoA, eoB, eoC, eoD;
            public:
                pos_rotate(const char* name, char face, int turns,
                        const std::vector <int> &ord);

                virtual bool fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &);

                virtual bool build_nsf(MEDDLY::dd_edge &R);

            private:
                static void rotate_pieces(int A, int B, int C, int D,
                        minterm &x);
                void rotate_orientations(int A, int B, int C, int D,
                        minterm &x);

                static inline void rotate_levels(int &A, int &B, int &C, int &D)
                {
                    int t = D;
                    D = C;
                    C = B;
                    B = A;
                    A = t;
                }
        };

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

        void pieces_to_tiles(const MEDDLY::minterm &mt,
                std::vector <char> &tiles) const;

        void orientations_to_tiles(const MEDDLY::minterm &mt,
                std::vector <char> &tiles) const;

        void both_to_tiles(const MEDDLY::minterm &mt,
                std::vector <char> &tiles) const;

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
};

// ******************************************************************
// *                                                                *
// *                     rubik::rotate  methods                     *
// *                                                                *
// ******************************************************************

rubik::rotate::rotate(const char* name, char _face, int _turns,
        const std::vector <int> &ord) : event(name), order(ord)
{
    face = _face;
    turns = _turns;
    assert(turns>0);
    assert(turns<4);

    switch (face) {
        case 'F':
        case 'B':
                    face_axis = 'x';
                    break;

        case 'L':
        case 'R':
                    face_axis = 'y';
                    break;

        case 'U':
        case 'D':
                    face_axis = 'z';
                    break;

        default:
            face_axis = 0;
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
        for (unsigned k=1; k<mtc.getNumVars(); k++) {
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

void rubik::rotate::xp_rotate_y(int xp_lvl, int y_lvl,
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
        for (unsigned k=1; k<mtc.getNumVars(); k++) {
            if (u_x_lvl == k) {
                m.setVars(k, DONT_CARE, reorient(y));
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

rubik::pos_rotate::pos_rotate(const char* name, char _face, int _turns,
        const std::vector <int> &ord) : rotate(name, _face, _turns, ord)
{
    // Set the pieces to be rotated
    switch (face) {
        case 'U':
            // corner pieces
            cpA = order[var_ULF_piece];
            cpB = order[var_UBL_piece];
            cpC = order[var_URB_piece];
            cpD = order[var_UFR_piece];
            // corner orientations
            coA = order[var_ULF_orient];
            coB = order[var_UBL_orient];
            coC = order[var_URB_orient];
            coD = order[var_UFR_orient];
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
            return;

        case 'D':
            // corner pieces
            cpA = order[var_DFL_piece];
            cpB = order[var_DRF_piece];
            cpC = order[var_DBR_piece];
            cpD = order[var_DLB_piece];
            // corner orientations
            coA = order[var_DFL_orient];
            coB = order[var_DRF_orient];
            coC = order[var_DBR_orient];
            coD = order[var_DLB_orient];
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
            return;

        case 'R':
            // corner pieces
            cpA = order[var_UFR_piece];
            cpB = order[var_URB_piece];
            cpC = order[var_DBR_piece];
            cpD = order[var_DRF_piece];
            // corner orientations
            coA = order[var_UFR_orient];
            coB = order[var_URB_orient];
            coC = order[var_DBR_orient];
            coD = order[var_DRF_orient];
            // edge pieces
            epA = order[var_UR_piece];
            epB = order[var_RB_piece];
            epC = order[var_DR_piece];
            epD = order[var_RF_piece];
            // edge orientations
            eoA = order[var_UL_orient];
            eoB = order[var_LB_orient];
            eoC = order[var_DL_orient];
            eoD = order[var_LF_orient];
            return;

        case 'L':
            // corner pieces
            cpA = order[var_ULF_piece];
            cpB = order[var_DFL_piece];
            cpC = order[var_DLB_piece];
            cpD = order[var_UBL_piece];
            // corner orientations
            coA = order[var_ULF_orient];
            coB = order[var_DFL_orient];
            coC = order[var_DLB_orient];
            coD = order[var_UBL_orient];
            // edge pieces
            epA = order[var_UL_piece];
            epB = order[var_LF_piece];
            epC = order[var_DL_piece];
            epD = order[var_LB_piece];
            // edge orientations
            eoA = order[var_UL_orient];
            eoB = order[var_LF_orient];
            eoC = order[var_DL_orient];
            eoD = order[var_LB_orient];
            return;

        case 'F':
            // corner pieces
            cpA = order[var_UFR_piece];
            cpB = order[var_DRF_piece];
            cpC = order[var_DFL_piece];
            cpD = order[var_ULF_piece];
            // corner orientations
            coA = order[var_UFR_orient];
            coB = order[var_DRF_orient];
            coC = order[var_DFL_orient];
            coD = order[var_ULF_orient];
            // edge pieces
            epA = order[var_UF_piece];
            epB = order[var_RF_piece];
            epC = order[var_DF_piece];
            epD = order[var_LF_piece];
            // edge orientations
            eoA = order[var_UF_orient];
            eoB = order[var_RF_orient];
            eoC = order[var_DF_orient];
            eoD = order[var_LF_orient];
            return;

        case 'B':
            // corner pieces
            cpA = order[var_URB_piece];
            cpB = order[var_UBL_piece];
            cpC = order[var_DLB_piece];
            cpD = order[var_DBR_piece];
            // corner orientations
            coA = order[var_URB_orient];
            coB = order[var_UBL_orient];
            coC = order[var_DLB_orient];
            coD = order[var_DBR_orient];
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
            return;

        default:
            assert(false);
    }
}

// *************************************************************

bool rubik::pos_rotate::fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &next)
{
    next.setFrom(curr);
    for (int t=0; t<turns; t++) {
        rotate_pieces(cpA, cpB, cpC, cpD, next);
        rotate_pieces(epA, epB, epC, epD, next);
        rotate_orientations(coA, coB, coC, coD, next);
        rotate_orientations(eoA, eoB, eoC, eoD, next);
    }
    return true;
}

// *************************************************************

bool rubik::pos_rotate::build_nsf(MEDDLY::dd_edge &R)
{
    int ncpA = -cpA;
    int ncpB = -cpB;
    int ncpC = -cpC;
    int ncpD = -cpD;
    int ncoA = -coA;
    int ncoB = -coB;
    int ncoC = -coC;
    int ncoD = -coD;
    int nepA = -epA;
    int nepB = -epB;
    int nepC = -epC;
    int nepD = -epD;
    int neoA = -eoA;
    int neoB = -eoB;
    int neoC = -eoC;
    int neoD = -eoD;
    for (int t=0; t<turns; t++) {
        rotate_levels(ncpA, ncpB, ncpC, ncpD);
        rotate_levels(ncoA, ncoB, ncoC, ncoD);
        rotate_levels(nepA, nepB, nepC, nepD);
        rotate_levels(neoA, neoB, neoC, neoD);
    }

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

    //
    // Build portions of the relation, AND them together
    //
    dd_edge r(R);
    R.getForest()->createConstant(true, R);

    if (cpA && cpB && cpC && cpD)
    {
        xp_equals_y(ncpA, cpA, identity, r);
        R *= r;
        xp_equals_y(ncpB, cpB, identity, r);
        R *= r;
        xp_equals_y(ncpC, cpC, identity, r);
        R *= r;
        xp_equals_y(ncpD, cpD, identity, r);
        R *= r;
    }

    if (coA && coB && coC && coD)
    {
        xp_rotate_y(ncoA, coA, identity, r);
        R *= r;
        xp_rotate_y(ncoB, coB, identity, r);
        R *= r;
        xp_rotate_y(ncoC, coC, identity, r);
        R *= r;
        xp_rotate_y(ncoD, coD, identity, r);
        R *= r;
    }

    if (epA && epB && epC && epD)
    {
        xp_equals_y(nepA, epA, identity, r);
        R *= r;
        xp_equals_y(nepB, epB, identity, r);
        R *= r;
        xp_equals_y(nepC, epC, identity, r);
        R *= r;
        xp_equals_y(nepD, epD, identity, r);
        R *= r;
    }

    if (eoA && eoB && eoC && eoD)
    {
        xp_rotate_y(neoA, eoA, identity, r);
        R *= r;
        xp_rotate_y(neoB, eoB, identity, r);
        R *= r;
        xp_rotate_y(neoC, eoC, identity, r);
        R *= r;
        xp_rotate_y(neoD, eoD, identity, r);
        R *= r;
    }

    return true;
}

// *************************************************************

void rubik::pos_rotate::rotate_pieces(int A, int B, int C, int D, minterm &x)
{
    if (A && B && C && D) {
        int tD = x.getVar(D);
        x.setVar(D, x.getVar(C));
        x.setVar(C, x.getVar(B));
        x.setVar(B, x.getVar(A));
        x.setVar(A, tD);
    }
}

// *************************************************************

void rubik::pos_rotate::rotate_orientations(int A, int B, int C, int D,
        minterm &x)
{
    if (A && B && C && D) {
        int tD = x.getVar(D);
        x.setVar(D, reorient(x.getVar(C)));
        x.setVar(C, reorient(x.getVar(B)));
        x.setVar(B, reorient(x.getVar(A)));
        x.setVar(A, reorient(tD));
    }
}

// ******************************************************************
// *                                                                *
// *                         rubik  methods                         *
// *                                                                *
// ******************************************************************

rubik::rubik() : varorder(40)
{
    size = '3';
    for_each_pos_what_cubie = true;
    encode = 'b';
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

    // tbd
    return false;
}

// *************************************************************

void rubik::show_usage(std::ostream &out, const char* arg0)
{
    show_synopsis(out, arg0, "[options]");

    show_description(out, "MODEL DESCRIPTION", "Model of Rubik's cube. Default is the 3x3x3 cube. There are options to limit moves, limit the cube state, and set the type of encoding used.");

    show_section(out, "MODEL ADJUSTMENTS");
    show_switch(out, "-2", "Model a 2x2x2 cube.");
    show_switch(out, "-3", "Model a 3x3x3 cube (default).");
    out << "\n";
    show_switch(out, "-pos", "System state is, for each position, which piece is there (plus its orientation information).");
    show_switch(out, "-piece", "System state is, for each piece, where is it (plus its orientation information).");
    out << "\n";
    show_switch(out, "-encodeP", "Encode pieces only; no orientations.");
    show_switch(out, "-encodeO", "Encode orientations only; no peices.");
    show_switch(out, "-encodeB", "Encode pieces and orientations (default).");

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
    out << "Initializing " << size << 'x' << size << "x" << size << " model\n";

    //
    // Make all variables we need
    //
    MEDDLY::variable* allvars[40];
    for (unsigned i=0; i<40; i++) {
        allvars[i] = nullptr;
    }
    if (encode_piece()) {
        makevar(allvars, var_ULF_piece, "ULF", 8);
        makevar(allvars, var_UFR_piece, "UFR", 8);
        makevar(allvars, var_URB_piece, "URB", 8);
        makevar(allvars, var_UBL_piece, "UBL", 8);
        makevar(allvars, var_DLB_piece, "DLB", 8);
        makevar(allvars, var_DBR_piece, "DBR", 8);
        makevar(allvars, var_DRF_piece, "DRF", 8);
        makevar(allvars, var_DFL_piece, "DFL", 8);
        if ('3' == size) {
            makevar(allvars, var_UL_piece, "UL", 12);
            makevar(allvars, var_UF_piece, "UF", 12);
            makevar(allvars, var_UR_piece, "UR", 12);
            makevar(allvars, var_UB_piece, "UB", 12);
            makevar(allvars, var_RB_piece, "RB", 12);
            makevar(allvars, var_RF_piece, "RF", 12);
            makevar(allvars, var_LB_piece, "LB", 12);
            makevar(allvars, var_LF_piece, "LF", 12);
            makevar(allvars, var_DL_piece, "DL", 12);
            makevar(allvars, var_DF_piece, "DF", 12);
            makevar(allvars, var_DR_piece, "DR", 12);
            makevar(allvars, var_DB_piece, "DB", 12);
        }
    } // encode pieces
    if (encode_orientation()) {
        makevar(allvars, var_ULF_orient, "ULF_o", 3);
        makevar(allvars, var_UFR_orient, "UFR_o", 3);
        makevar(allvars, var_URB_orient, "URB_o", 3);
        makevar(allvars, var_UBL_orient, "UBL_o", 3);
        makevar(allvars, var_DLB_orient, "DLB_o", 3);
        makevar(allvars, var_DBR_orient, "DBR_o", 3);
        makevar(allvars, var_DRF_orient, "DRF_o", 3);
        makevar(allvars, var_DFL_orient, "DFL_o", 3);
        if ('3' == size) {
            makevar(allvars, var_UL_orient, "UL_o", 3);
            makevar(allvars, var_UF_orient, "UF_o", 3);
            makevar(allvars, var_UR_orient, "UR_o", 3);
            makevar(allvars, var_UB_orient, "UB_o", 3);
            makevar(allvars, var_RB_orient, "RB_o", 3);
            makevar(allvars, var_RF_orient, "RF_o", 3);
            makevar(allvars, var_LB_orient, "LB_o", 3);
            makevar(allvars, var_LF_orient, "LF_o", 3);
            makevar(allvars, var_DL_orient, "DL_o", 3);
            makevar(allvars, var_DF_orient, "DF_o", 3);
            makevar(allvars, var_DR_orient, "DR_o", 3);
            makevar(allvars, var_DB_orient, "DB_o", 3);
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

    //
    // Random testing
    //


    MEDDLY::minterm_coll mtc(1, get_domain(), MEDDLY::SET);
    build_initial(mtc);

    out << "Got initial state: ";
    mtc.at(0).show(out);
    out << "\n";
    show_state(out, mtc.at(0));

    pos_rotate R("U", 'U', 3, varorder);

    MEDDLY::minterm next(get_domain(), MEDDLY::SET);
    R.fire(mtc.at(0), next);

    out << "After firing U\n";
    next.show(out);
    out << "\n";
    show_state(out, next);

    //
    // Build events
    //
    // add_event(new pos_rotate("U", 'U', 3, varorder));

    // TBD: more events

    return false;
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
    for (i=0; i<8; i++) {
        const int j = varorder[20+i];
        if (j) init.unused().setVar(j, 2);  // all z
    }
    for (i=0; i<12; i++) {
        const int j = varorder[28+i];
        if (j) init.unused().setVar(j, (1==i/4) ? 1 : 2);  // all z
    }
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

    switch (encode) {
        case 'p':
            pieces_to_tiles(mt, tiles);
            break;

        case 'o':
            orientations_to_tiles(mt, tiles);
            break;

        case 'b':
            both_to_tiles(mt, tiles);
            break;

        default:
            assert(false);
    }

    //
    // Display the tiles
    //

    //
    //             +-----------+
    //             | U : U : U |
    //             | U : U : U |
    //             | U : U : U |
    // +-----------+-----------+-----------+-----------+
    // | L : L : L | F : F : F | R : R : R | B : B : B |
    // | L : L : L | F : F : F | R : R : R | B : B : B |
    // | L : L : L | F : F : F | R : R : R | B : B : B |
    // +-----------+-----------+-----------+-----------+
    //             | D : D : D |
    //             | D : D : D |
    //             | D : D : D |
    //             +-----------+
    //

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

// *************************************************************

inline void set_corner_piece(const MEDDLY::minterm &mt, unsigned v,
        unsigned i1, unsigned i2, unsigned i3, std::vector <char> &tiles)
{
    if (v) {
        char x = '0' + mt.getVar(v);
        tiles.at(i1) = x;
        tiles.at(i2) = x;
        tiles.at(i3) = x;
    }
}

inline void set_edge_piece(const MEDDLY::minterm &mt, unsigned v,
        unsigned i1, unsigned i2, std::vector <char> &tiles)
{
    if (v) {
        char x = 'z' - mt.getVar(v);
        tiles.at(i1) = x;
        tiles.at(i2) = x;
    }
}

void rubik::pieces_to_tiles(const MEDDLY::minterm &mt,
        std::vector <char> &tiles) const
{
    //             | 0 : 1 : 2 |
    //             | 3 : U : 5 |
    //             | 6 : 7 : 8 |
    // | 9 : 10: 11| 18: 19: 20| 27: 28: 29| 36: 37: 38|
    // | 12: L : 14| 21: F : 23| 30: R : 32| 39: B : 41|
    // | 15: 16: 17| 24: 25: 26| 33: 34: 35| 42: 43: 44|
    //             | 45: 46: 47|
    //             | 48: D : 50|
    //             | 51: 52: 53|

    set_corner_piece(mt, varorder[var_ULF_piece], 18, 11,  6, tiles);
    set_corner_piece(mt, varorder[var_UFR_piece], 27, 20,  8, tiles);
    set_corner_piece(mt, varorder[var_URB_piece], 36, 29,  2, tiles);
    set_corner_piece(mt, varorder[var_UBL_piece],  9, 38,  0, tiles);
    set_corner_piece(mt, varorder[var_DLB_piece], 44, 15, 51, tiles);
    set_corner_piece(mt, varorder[var_DBR_piece], 35, 42, 53, tiles);
    set_corner_piece(mt, varorder[var_DRF_piece], 26, 33, 47, tiles);
    set_corner_piece(mt, varorder[var_DFL_piece], 17, 24, 45, tiles);

    set_edge_piece(mt, varorder[var_UL_piece],  3, 10, tiles);
    set_edge_piece(mt, varorder[var_UF_piece],  7, 19, tiles);
    set_edge_piece(mt, varorder[var_UR_piece],  5, 28, tiles);
    set_edge_piece(mt, varorder[var_UB_piece],  1, 37, tiles);
    set_edge_piece(mt, varorder[var_RB_piece], 32, 39, tiles);
    set_edge_piece(mt, varorder[var_RF_piece], 23, 30, tiles);
    set_edge_piece(mt, varorder[var_LB_piece], 41, 12, tiles);
    set_edge_piece(mt, varorder[var_LF_piece], 14, 21, tiles);
    set_edge_piece(mt, varorder[var_DL_piece], 16, 48, tiles);
    set_edge_piece(mt, varorder[var_DF_piece], 25, 46, tiles);
    set_edge_piece(mt, varorder[var_DR_piece], 34, 50, tiles);
    set_edge_piece(mt, varorder[var_DB_piece], 52, 43, tiles);
}

// *************************************************************

inline void set_orientation(const MEDDLY::minterm &mt, unsigned v,
        int ix, int iy, int iz, std::vector <char> &tiles)
{
    if (v) {
        switch (mt.getVar(v)) {
            case 0:
                assert(ix>=0);
                tiles[ix] = 'x';
                break;
            case 1:
                assert(iy>=0);
                tiles[iy] = 'y';
                break;
            case 2:
                assert(iz>=0);
                tiles[iz] = 'z';
                break;

            default:
                assert(false);
        }
    }
}

void rubik::orientations_to_tiles(const MEDDLY::minterm &mt,
        std::vector <char> &tiles) const
{
    //             | 0 : 1 : 2 |
    //             | 3 :+Uz: 5 |
    //             | 6 : 7 : 8 |
    // | 9 : 10: 11| 18: 19: 20| 27: 28: 29| 36: 37: 38|
    // | 12:-Ly: 14| 21:+Fx: 23| 30:+Ry: 32| 39:-Bx: 41|
    // | 15: 16: 17| 24: 25: 26| 33: 34: 35| 42: 43: 44|
    //             | 45: 46: 47|
    //             | 48:-Dz: 50|
    //             | 51: 52: 53|

    set_orientation(mt, varorder[var_ULF_orient], 18, 11,  6, tiles);
    set_orientation(mt, varorder[var_UFR_orient], 20, 27,  8, tiles);
    set_orientation(mt, varorder[var_URB_orient], 36, 29,  2, tiles);
    set_orientation(mt, varorder[var_UBL_orient], 38,  9,  0, tiles);
    set_orientation(mt, varorder[var_DLB_orient], 44, 15, 51, tiles);
    set_orientation(mt, varorder[var_DBR_orient], 42, 35, 53, tiles);
    set_orientation(mt, varorder[var_DRF_orient], 26, 33, 47, tiles);
    set_orientation(mt, varorder[var_DFL_orient], 24, 17, 45, tiles);

    set_orientation(mt, varorder[var_UL_orient], -1, 10,  3, tiles);
    set_orientation(mt, varorder[var_UF_orient], 19, -1,  7, tiles);
    set_orientation(mt, varorder[var_UR_orient], -1, 28,  5, tiles);
    set_orientation(mt, varorder[var_UB_orient], 37, -1,  1, tiles);
    set_orientation(mt, varorder[var_RB_orient], 39, 32, -1, tiles);
    set_orientation(mt, varorder[var_RF_orient], 23, 30, -1, tiles);
    set_orientation(mt, varorder[var_LB_orient], 41, 12, -1, tiles);
    set_orientation(mt, varorder[var_LF_orient], 21, 14, -1, tiles);
    set_orientation(mt, varorder[var_DL_orient], -1, 16, 48, tiles);
    set_orientation(mt, varorder[var_DF_orient], 25, -1, 46, tiles);
    set_orientation(mt, varorder[var_DR_orient], -1, 34, 50, tiles);
    set_orientation(mt, varorder[var_DB_orient], 43, -1, 52, tiles);
}

// *************************************************************

void rubik::both_to_tiles(const MEDDLY::minterm &mt,
        std::vector <char> &tiles) const
{
    //             | 0 : 1 : 2 |
    //             | 3 :+Uz: 5 |
    //             | 6 : 7 : 8 |
    // | 9 : 10: 11| 18: 19: 20| 27: 28: 29| 36: 37: 38|
    // | 12:-Ly: 14| 21:+Fx: 23| 30:+Ry: 32| 39:-Bx: 41|
    // | 15: 16: 17| 24: 25: 26| 33: 34: 35| 42: 43: 44|
    //             | 45: 46: 47|
    //             | 48:-Dz: 50|
    //             | 51: 52: 53|
}


// ******************************************************************
// *                              main                              *
// ******************************************************************

/*

int main()
{
    try {

        std::vector <int> varorder(40);
        for (int i=0; i<40; i++) {
            varorder[i] = (i<8) ? i+1 : 0;
        }

        rubik::pos_rotate R("U", 'U', 3, varorder);

        MEDDLY::initialize();

        int sizes[40];
        for (int i=0; i<8; i++) sizes[i] = 8;
        for (int i=8; i<20; i++) sizes[i] = 12;
        for (int i=20; i<40; i++) sizes[i] = 3;
        domain* D = domain::createBottomUp(sizes, 40);

        forest* mxd = forest::create(D, RELATION, range_type::BOOLEAN,
                        edge_labeling::MULTI_TERMINAL);

        dd_edge e(mxd);
        R.build_nsf(e);


        ostream_output out(std::cout);
        out << "Build NSF for event " << R.get_name() << ":\n";
        e.showRelation(out);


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


    return 0;
}

*/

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

//        R.generate(out, true, true);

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

