/*
    Meddly: Multi-terminal and Edge-valued Decision Diagram LibrarY.
    Copyright (C) 2009, Iowa State University Research Foundation, Inc.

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

#include <iostream>
#include <cassert>

#include "meddly/meddly.h"
#include "utils/rsgen_model.h"

/*
    Model for knight's tour on a RxC chess board.
    Model state is, for each square on the board:
        3,  if there's a knight present, and we can return to this square
            (reserved for initial state only)
        2,  if there's a knight present, and we cannot return to this square
        1,  if we can move a knight to this square
        0,  if we cannot move a knight to this square.

    To get a solution, we must generate the distance function,
    and find a backwards path from state [2, 0, 0, ...]
    to initial state [3, 1, 1, ...].
*/
class knight_tour : public rsgen_model {
    public:
        knight_tour();

        inline bool has_dimensions() const {
            return (R>0) && (C>0);
        }
        inline unsigned get_R() const {
            return R;
        }
        inline unsigned get_C() const {
            return C;
        }
        inline void getpos(unsigned num, unsigned &r, unsigned &c) const
        {
            /*
            if ((num<0) || (num >= int(R*C))) {
                r=-1;
                c=-1;
                return;
            }
            */
            r = num % R;
            c = num / R;
        }
        inline unsigned posnum(unsigned r, unsigned c) const {
            return r + c*R;
        }
        inline unsigned pos2level(unsigned r, unsigned c) const {
            return level4pos[ posnum(r, c) ];
        }

        virtual bool process_arg(unsigned &i, const char** argv);
        virtual void show_usage(std::ostream &out, const char* arg0);

        virtual bool build_model(MEDDLY::output &out);
        virtual void build_initial(MEDDLY::minterm_coll &init);

        virtual void after_generation(MEDDLY::output &out,
                const MEDDLY::dd_edge &e);

    protected:
        inline void add_if_valid(int r, int c, std::vector <unsigned> &m) const
        {
            if (r<0)        return;
            if (c<0)        return;
            if (r>=int(R))  return;
            if (c>=int(C))  return;
            m.push_back(posnum( unsigned(r), unsigned(c) ));
        }

        void show_state(MEDDLY::output &out, const MEDDLY::minterm &st) const;

        kron_event* make_move(unsigned r, unsigned c, int dr, int dc);

        void var_order_by_rows();
        void var_order_by_moves();
        void fill_movelist(unsigned r, unsigned c,
                std::vector <unsigned> &moves) const;
        void show_var_order(MEDDLY::output &s) const;

    private:
        unsigned R;
        unsigned C;
        bool closed;
        bool moveorder;

        std::vector <level_delta> updates;
        std::vector <unsigned> level4pos;
};

// ******************************************************************

knight_tour::knight_tour()
{
    R = C = 0;
    closed = true;
    moveorder = true;
}

// ******************************************************************

bool knight_tour::process_arg(unsigned &i, const char** argv)
{
    if (rsgen_model::process_arg(i, argv)) return true;

    if (0==strcmp("-closed", argv[i])) {
        closed = true;
        ++i;
        return true;
    }
    if (0==strcmp("-open", argv[i])) {
        closed = false;
        ++i;
        return true;
    }
    if (0==strcmp("-Omove", argv[i])) {
        moveorder = true;
        ++i;
        return true;
    }
    if (0==strcmp("-Orow", argv[i])) {
        moveorder = false;
        ++i;
        return true;
    }

    //
    // Should be the size in format RxC
    // We allow more than one digit for R and C
    // because we are optimists.
    //

    bool saw_x = false;
    R = 0;
    C = 0;
    for (const char* arg = argv[i]; *arg; ++arg) {

        if (('x' == *arg) || ('X' == *arg)) {
            if (saw_x) return false;
            saw_x = true;
            continue;
        }

        if ((*arg < '0') || (*arg > '9')) {
            return false;
        }

        if (saw_x) {
            // next digit of C
            C *= 10;
            C += *arg - '0';
        } else {
            // next digit of R
            R *= 10;
            R += *arg - '0';
        }
    }

    ++i;
    return true;
}

// ******************************************************************

void knight_tour::show_usage(std::ostream &out, const char* arg0)
{
    using namespace HELP;

    show_synopsis(out, arg0, "[options] RxC");

    show_description(out, "MODEL DESCRIPTION", "Knight's tour model. We start with a knight in one corner of the chess board. We can use the standard knight moves in chess except we remember if a square has been visited before or not (with slight exception for the starting position). If reachable states are generated, we show the cardinality, and indicate if a complete tour is possible. If distances are generated, we can construct a tour if one is possible.");

    show_section(out, "SIZE PARAMETERS");
    show_switch(out, "R", "Number of rows in the chess board");
    show_switch(out, "C", "Number of columns in the chess board");

    show_section(out, "TOUR TYPES");
    show_switch(out, "-closed", "Only consider closed tours, that end at the starting position", closed);
    show_switch(out, "-open", "Allow open tours starting from anywhere", !closed);

    show_section(out, "VARIABLE ORDERING");
    show_switch(out, "-Omove", "Variable order based on moves", moveorder);
    show_switch(out, "-Orow", "Variable order based on rows", !moveorder);

    rsgen_model::show_usage(out);
}

// ******************************************************************

bool knight_tour::build_model(MEDDLY::output &out)
{
    if ((R<=0) || (C<=0)) {
        std::cerr << "Missing or bad size.\n";
        return false;
    }
    out << "Knight's tour model, chess board has " << R << " rows and "
        << C << " columns.\n";
    if (closed) {
        out << "Considering only closed tours.\n";
    } else {
        out << "Considering open and closed tours.\n";
    }

    if (moveorder) {
        var_order_by_moves();
    } else {
        var_order_by_rows();
    }
    show_var_order(out);

    //
    // Initialize domain
    //
    int* sizes = new int[R*C];
    for (int i=R*C-1; i>=0; i--) sizes[i] = 3;
    if (closed) {
        sizes[0] = 4;
    }
    set_domain(MEDDLY::domain::createBottomUp(sizes, R*C));
    delete[] sizes;

    //
    // Add possible moves
    //
    for (unsigned r=0; r<R; r++) {
        for (unsigned c=0; c<C; c++) {
            add_event(make_move(r, c, +1, +2));
            add_event(make_move(r, c, +1, -2));
            add_event(make_move(r, c, +2, +1));
            add_event(make_move(r, c, +2, -1));
            add_event(make_move(r, c, -1, +2));
            add_event(make_move(r, c, -1, -2));
            add_event(make_move(r, c, -2, +1));
            add_event(make_move(r, c, -2, -1));
        } // for c
    } // for r

    return true;
}

// ******************************************************************

void knight_tour::build_initial(MEDDLY::minterm_coll &init)
{
    if (closed) {
        init.unused().setAllVars(1);
        init.unused().setVar(pos2level(0,0), 3);
        init.pushUnused();
        return;
    }
    for (unsigned r=0; r<R; r++) {
        for (unsigned c=0; c<C; c++) {
            init.unused().setAllVars(1);
            init.unused().setVar(pos2level(r, c), 2);
            init.pushUnused();
            init.expandIfNecessary();
        }
    }
}

// ******************************************************************

void knight_tour::after_generation(MEDDLY::output &out,
                const MEDDLY::dd_edge &rs)
{
    using namespace MEDDLY;

    forest* mdd = rs.getForest();

    if (!mdd) return;

    if ('b' == get_set_type()) {
        show_cardinality(out, rs);
    }

    out << "Building set of completed "
        << (closed ? "closed" : "open or closed")
        << " tours...\n";
    out.flush();

    minterm_coll finish(1, mdd);
    if (closed) {
        finish.unused().setAllVars(0);
        finish.unused().setVar(pos2level(0,0), 2);
        if ('b' == get_set_type()) {
            finish.unused().setValue(true);
        } else {
            finish.unused().setValue(0);
        }
        finish.pushUnused();
    } else {
        for (unsigned r=0; r<R; r++) {
            for (unsigned c=0; c<C; c++) {
                finish.unused().setAllVars(0);
                finish.unused().setVar(pos2level(r,c), 2);
                if ('b' == get_set_type()) {
                    finish.unused().setValue(true);
                } else {
                    finish.unused().setValue(0);
                }
                finish.pushUnused();
                finish.expandIfNecessary();
            }
        }
    }

    dd_edge completed(mdd);
    /*
        not sure what to do about 'i'
    */
    if ('b' == get_set_type()) {
        finish.buildFunctionMax(false, completed);
        apply(INTERSECTION, rs, completed, completed);
        long c;
        apply(CARDINALITY, completed, c);
        out << "There are " << c << " possible final positions\n";
        if (c) {
            out << "There is at least one ";
        } else {
            out << "There are no ";
        }
        out << (closed ? "closed" : "open or closed")
            << " tour";
        if (0==c) out << "s";
        out << "\n";
    } else {
        // this should be correct for '+'
        rangeval infty(range_special::PLUS_INFINITY, range_type::INTEGER);
        finish.buildFunctionMin(infty, completed);
        apply(MAXIMUM, rs, completed, completed);

        std::vector <minterm> slist;
        std::vector <event*> elist;
        dd_edge::iterator last = completed.begin();
        if (last) {
            out << "Generating a tour...\n";
            find_shortest(rs, *last, slist, elist);
            for (unsigned d=0; d<slist.size(); d++) {
                out << "Step " << d << ":\n";
                show_state(out, slist[d]);
                out << "\n";
            }
        } else {
            out << "There are no "
                << (closed ? "closed" : "open or closed")
                << " tours\n";
        }
    }
}

// ******************************************************************

void knight_tour::show_state(MEDDLY::output &out, const MEDDLY::minterm &s)
    const
{
    const char* stchar = " .kk";

    for (unsigned r=0; r<R; r++) {
        if (r) {
            out.put('\t');
            for (unsigned c=0; c<C; c++) {
                if (c) out.put('+');
                out.put("---");
            }
            out.put('\n');
        }
        out.put('\t');
        for (int c=0; c<int(C); c++) {
            if (c) out.put('|');
            out.put(' ');
            out.put(stchar[s.getVar(pos2level(r,c))]);
            out.put(' ');
        }
        out.put('\n');
    }
}

// ******************************************************************

rsgen_model::kron_event*
knight_tour::make_move(unsigned r, unsigned c, int dr, int dc)
{
    const int newr = int(r) + dr;
    if (newr<0) return nullptr;
    const unsigned rp = unsigned(newr);
    if (rp >= R) return nullptr;

    const int newc = int(c) + dc;
    if (newc<0) return nullptr;
    const unsigned cp = unsigned(newc);
    if (cp >= C) return nullptr;

    updates.clear();
    level_delta LD;
    if (closed && (0==r) && (0==c)) {
        LD.set(pos2level(r, c), 3, 1);
        updates.push_back(LD);
    }
    LD.set(pos2level(r, c), 2, 0);
    updates.push_back(LD);
    LD.set(pos2level(rp, cp), 1, 2);
    updates.push_back(LD);

    return new kron_event("move", updates);
}

// ******************************************************************

void knight_tour::var_order_by_rows()
{
    level4pos.resize(R*C);
    unsigned lvl=1;
    for (int r=0; r<int(R); r++) {
        for (int c=0; c<int(C); c++) {
            level4pos[ posnum(r, c) ] = lvl;
            ++lvl;
        }
    } // for n
}

// ******************************************************************

void knight_tour::var_order_by_moves()
{
    level4pos.resize(R*C);
    unsigned i;
    for (i=0; i<level4pos.size(); i++) {
        level4pos[i] = 0;
    }

    std::vector <unsigned> queue;
    std::vector <unsigned> movelist;

    unsigned lvl = 1;
    level4pos[0] = lvl;
    ++lvl;
    queue.push_back(0);
    i=0;
    while (i<queue.size()) {
        unsigned r, c;
        getpos(queue[i], r, c);
        fill_movelist(r, c, movelist);

        for (unsigned j=0; j<movelist.size(); j++) {
            const unsigned mv = movelist[j];
            if (level4pos[mv]) continue;
            queue.push_back(mv);
            level4pos[mv] = lvl;
            ++lvl;
        }

        ++i;
    }
}

// ******************************************************************

void knight_tour::fill_movelist(unsigned n, unsigned m,
        std::vector <unsigned> &moves) const
{
    const int r = int(n);
    const int c = int(m);

    moves.clear();
    add_if_valid(r +1, c +2, moves);
    add_if_valid(r +1, c -2, moves);
    add_if_valid(r -1, c +2, moves);
    add_if_valid(r -1, c -2, moves);

    add_if_valid(r +2, c +1, moves);
    add_if_valid(r +2, c -1, moves);
    add_if_valid(r -2, c +1, moves);
    add_if_valid(r -2, c -1, moves);
}

// ******************************************************************

void knight_tour::show_var_order(MEDDLY::output &s) const
{
    s << "Using variable order:\n";
    for (unsigned r=0; r<R; r++) {
        for (unsigned c=0; c<C; c++) {
            s.put(level4pos[ posnum(r, c) ], 3);
            s.put(' ');
        }
        s.put('\n');
    } // for n
}

// ******************************************************************

int main(int argc, const char** argv)
{
    knight_tour T;

    unsigned nArgs = (unsigned)argc;
    unsigned i=1;

    while (i < nArgs) {
        if (!T.process_arg(i, argv)) {
            T.show_usage(std::cerr, argv[0]);
            return 1;
        }
    }
    if (!T.has_dimensions()) {
        T.show_usage(std::cerr, argv[0]);
        return 1;
    }

    try {
        MEDDLY::initialize();
        MEDDLY::ostream_output out(std::cout);

        if (!T.build_model(out)) {
            T.show_usage(std::cerr, argv[0]);
            return 1;
        }
        T.generate(out, true, true);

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

