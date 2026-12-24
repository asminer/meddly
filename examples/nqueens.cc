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

/*
    Builds the set of solutions to the N-queens problem for
    user-specified N.

    In other words, finds all possible ways to put N queens onto
    an NxN chessboard so that no queen is attacking any other queen.
    Clearly, we cannot have two queens in any given row, therefore
    every such solution must have exactly one queen in each row.
    We use an MDD with N variables, with variable x_i indicating
    the column position (from 1 to N) for the queen in row i.
*/

#define NEW_NQUEENS

#ifdef NEW_NQUEENS

#include <iostream>
#include "meddly/meddly.h"
#include "utils/cnstr_model.h"

class nqueens : public cnstr_model {
    public:
        nqueens();

        virtual bool process_arg(unsigned &i, const char** argv);
        virtual void show_usage(std::ostream &out, const char* arg0);

        virtual bool build_model(MEDDLY::output &out);

    protected:
        virtual void show_solution(MEDDLY::output &out,
                const MEDDLY::minterm &s) const;


        inline constraint* not_equal(unsigned v1, unsigned v2, int d) const
        {
            return new compare_two_vars(*get_domain(),
                    v1, comparison::NE, v2, d);
        }

    private:
        unsigned N;
        char modtype;
            // 'f': flat comparisons
            // 'g': group by variable pairs
        bool coluniq;
};

// ******************************************************************
// *                        nqueens  methods                        *
// ******************************************************************

nqueens::nqueens()
{
    N = 0;
    modtype = 'q';
    coluniq = true;

    set_garbage('m');
    set_threshold(200);
    set_solve_method('f');
}

// ******************************************************************

bool nqueens::process_arg(unsigned &i, const char** argv)
{
    if (cnstr_model::process_arg(i, argv)) return true;

    if (0==strcmp("-flat", argv[i])) {
        ++i;
        modtype = 'f';
        return true;
    }
    if (0==strcmp("-queen", argv[i])) {
        ++i;
        modtype = 'q';
        return true;
    }
    if (0==strcmp("-coluniq", argv[i])) {
        ++i;
        coluniq = true;
        return true;
    }
    if (0==strcmp("-colfill", argv[i])) {
        ++i;
        coluniq = false;
        return true;
    }

    if ('-' == argv[i][0])  return false;

    // assume this is the size
    int n = atoi(argv[i]);
    i++;
    if (n<=0) {
        return false;
    }
    N = unsigned(n);
    return true;
}

// ******************************************************************

void nqueens::show_usage(std::ostream &out, const char* arg0)
{
    using namespace HELP;

    show_synopsis(out, arg0, "[options] N");

    show_description(out, "MODEL DESCRIPTION", "Find ways to place N queens onto an NxN chessboard, so that no queen attacks any other queen.");

    show_section(out, "MODEL PARAMETERS");
    show_switch(out, "N", "board size and number of queens");
    out << "\n";
    show_switch(out, "-flat", "Flat model (list of comparisons)", 'f' == modtype);
    show_switch(out, "-queen", "One massive constraint per queen", 'q'==modtype);
    out << "\n";
    show_switch(out, "-coluniq", "Enforce uniqueness for columns", coluniq);
    show_switch(out, "-colfill", "Enforce at least one queen per column", !coluniq);

    cnstr_model::show_usage(out);
}

// ******************************************************************

bool nqueens::build_model(MEDDLY::output &out)
{
    if (N<1) {
        std::cerr << "Missing or bad size.\n";
        return false;
    }
    out << "Initializing constraints for placing " << N
        << " queens onto an " << N << "x" << N << " chessboard.\n";
    switch (modtype) {
        case 'f':
            out << "Flat model. ";
            break;

        case 'q':
            out << "Constraint per queen model. ";
            break;

        default:
            throw "Internal error: unknown modtype";
    }
    if (coluniq)    out << "No two queens in the same column.\n";
    else            out << "At least one queen per column.\n";
    out.flush();

    //
    // Initialize domain
    //
    int* sizes = new int[N+1];
    for (unsigned i=0; i<N; i++) {
        sizes[i] = N;
    }
    MEDDLY::domain* D = MEDDLY::domain::createBottomUp(sizes, N);
    set_domain(D);
    delete[] sizes;

    //
    // Add constraints
    //
    for (unsigned i=2; i<=N; i++) {
        // row i constraints wrt all previous rows

        if ('f' == modtype) {
            for (unsigned j=1; j<i; j++) {
                const int d = i-j;
                if (coluniq) {
                    add_constraint(not_equal(i, j, 0));
                }
                add_constraint(not_equal(i, j, d));
                add_constraint(not_equal(i, j, -d));
            }
        }
        if ('q' == modtype) {
            conjunction* queen = new conjunction(*D);
            for (unsigned j=1; j<i; j++) {
                const int d = i-j;
                if (coluniq) {
                    queen->add_term(not_equal(i, j, 0));
                }
                queen->add_term(not_equal(i, j, d));
                queen->add_term(not_equal(i, j, -d));
            }
            add_constraint(queen);
        }
    } // for i

    if (!coluniq) {
        for (unsigned c=0; c<N; c++) {
            compare_values* colfill = new compare_values(*D);
            for (unsigned k=1; k<=N; k++) {
                colfill->add_pair(k, c);
            }
            add_constraint(colfill);
        } // for c
    }

    return true;
}

// ******************************************************************

void nqueens::show_solution(MEDDLY::output &out, const MEDDLY::minterm &s)
    const
{
    out << "\n";
    for (unsigned i=0; i<N; i++) {
        if (i) {
            out.put('\t');
            for (unsigned j=0; j<N; j++) {
                if (j) out.put('+');
                out.put("---");
            }
            out.put('\n');
        }
        out.put('\t');
        for (int j=0; j<int(N); j++) {
            if (j) out.put('|');
            if (j == s.getVar(i+1)) {
                out.put(" Q ");
            } else {
                out.put(" . ");
            }
        }
        out.put('\n');
    }
}

// ******************************************************************
// *                          main program                          *
// ******************************************************************

int main(int argc, const char** argv)
{
    nqueens Q;

    unsigned nArgs = (unsigned)argc;
    unsigned i=1;

    if (1 == argc) {
        Q.show_usage(std::cerr, argv[0]);
        return 1;
    }

    while (i < nArgs) {
        if (!Q.process_arg(i, argv)) {
            Q.show_usage(std::cerr, argv[0]);
            return 1;
        }
    }

    try {
        MEDDLY::initialize();
        MEDDLY::ostream_output out(std::cout);

        if (!Q.build_model(out)) {
            Q.show_usage(std::cerr, argv[0]);
            return 1;
        }
        Q.find_solutions(out, true);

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

#else // not NEW_NQUEENS

#endif // if NEW_NQUEENS else


