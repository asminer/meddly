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

// #define DEBUG_CONSTRAINTS

#include "utils/cnstr_model.h"
#include "utils/timer.h"
#include "utils/zstream.h"

// ******************************************************************

inline void show_comparison(MEDDLY::output &out, cnstr_model::comparison cmp)
{
    switch (cmp) {
        case cnstr_model::comparison::EQ:   return out.put(" == ");
        case cnstr_model::comparison::NE:   return out.put(" != ");
        case cnstr_model::comparison::LT:   return out.put(" < ");
        case cnstr_model::comparison::LE:   return out.put(" <= ");
        case cnstr_model::comparison::GT:   return out.put(" > ");
        case cnstr_model::comparison::GE:   return out.put(" >= ");
    }
}

// ******************************************************************
// *                                                                *
// *                cnstr_model::constraint  methods                *
// *                                                                *
// ******************************************************************

cnstr_model::constraint::constraint(const MEDDLY::domain& D)
    : depends(D.getNumVariables())
{
    for (unsigned i=0; i<D.getNumVariables(); i++) {
        depends[i] = false;
    }
}

// ******************************************************************

cnstr_model::constraint::~constraint()
{
}

// ******************************************************************

void cnstr_model::constraint::show_deps(MEDDLY::output &out) const
{
    for (unsigned i=0; i<depends.size(); i++) {
        if (depends[i]) out.put('X');
        else            out.put('.');
    }
}

// ******************************************************************

bool cnstr_model::constraint::deps_less_than(const constraint* C) const
{
    if (!C) return true;
    MEDDLY_DCASSERT(depends.size() == C->depends.size());
    for (unsigned i=depends.size(); i; ) {
        --i;
        if (depends[i]) {
            if (!C->depends[i]) {
                return false;
            }
        } else {
            if (C->depends[i]) {
                return true;
            }
        }
    }
    // equal
    return false;
}

// ******************************************************************

bool cnstr_model::constraint::deps_equal(const constraint* C) const
{
    if (!C) return true;
    MEDDLY_DCASSERT(depends.size() == C->depends.size());
    for (unsigned i=depends.size(); i; ) {
        --i;
        if (depends[i]) {
            if (!C->depends[i]) {
                return false;
            }
        } else {
            if (C->depends[i]) {
                return false;
            }
        }
    }
    // equal
    return true;
}

// ******************************************************************
// *                                                                *
// *            cnstr_model::sorted_constraints  methods            *
// *                                                                *
// ******************************************************************

void cnstr_model::sorted_constraints::reverse()
{
    unsigned i, j;
    for (i=0, j=list.size()-1; i < j; ++i, --j) {
        constraint* t = list[i];
        list[i] = list[j];
        list[j] = t;
    }
}

// ******************************************************************

void cnstr_model::sorted_constraints::_add(constraint *c)
{
    list.push_back(c);
    for (unsigned i=list.size(); i; ) {
        --i;
        if (0==i) return;
        if (list[i]->deps_less_than(list[i-1])) {
            constraint* t = list[i];
            list[i] = list[i-1];
            list[i-1] = t;
        } else {
            return;
        }
    }
}

// ******************************************************************
// *                                                                *
// *             cnstr_model::compare_two_vars  methods             *
// *                                                                *
// ******************************************************************

cnstr_model::compare_two_vars::compare_two_vars(const MEDDLY::domain &D,
        unsigned _v1, comparison c, unsigned _v2, int d) : constraint(D)
{
    v1 = _v1;
    v2 = _v2;
    delta = d;
    cmp = c;

    add_dependency(v1);
    add_dependency(v2);
}

// ******************************************************************

void cnstr_model::compare_two_vars::build_edge(MEDDLY::dd_edge &r)
{
    using namespace MEDDLY;
    forest* mdd = r.getForest();

    if (v1 == v2) {
        //
        // Trivial case; probably shouldn't happen
        //
        if (delta) {
            mdd->createConstant(false, r);
        } else {
            mdd->createConstant(true, r);
        }
        return;
    }

    //
    // This assumes the MDD is fully reduced.
    //
    MEDDLY_DCASSERT(mdd->isFullyReduced());

    node_handle root;
    edge_value ev;

    if (v1 < v2) {
        unpacked_node* U2 = unpacked_node::newWritable(mdd, v2, FULL_ONLY);
        for (unsigned i2=0; i2<U2->getSize(); i2++) {
            unpacked_node* U1 = unpacked_node::newWritable(mdd, v1, FULL_ONLY);
            for (unsigned i1=0; i1<U1->getSize(); i1++) {
                U1->setFull(i1, mdd->handleForValue(eval(i1, i2)));
            } // for i1
            mdd->createReducedNode(U1, ev, root);
            MEDDLY_DCASSERT(ev.isVoid());
            U2->setFull(i2, root);
        } // for i2
        mdd->createReducedNode(U2, ev, root);
    } else {
        unpacked_node* U1 = unpacked_node::newWritable(mdd, v1, FULL_ONLY);
        for (unsigned i1=0; i1<U1->getSize(); i1++) {
            unpacked_node* U2 = unpacked_node::newWritable(mdd, v2, FULL_ONLY);
            for (unsigned i2=0; i2<U2->getSize(); i2++) {
                U2->setFull(i2, mdd->handleForValue(eval(i1, i2)));
            } // for i2
            mdd->createReducedNode(U2, ev, root);
            MEDDLY_DCASSERT(ev.isVoid());
            U1->setFull(i1, root);
        } // for i1
        mdd->createReducedNode(U1, ev, root);
    }
    MEDDLY_DCASSERT(ev.isVoid());
    r.set(root);
}

// ******************************************************************

void cnstr_model::compare_two_vars::show(MEDDLY::output &out) const
{
    out << "x_" << v1;
    show_comparison(out, cmp);
    out << "x_" << v2;
    if (delta<0) {
        out << delta;
    }
    if (delta>0) {
        out << "+" << delta;
    }
}

// ******************************************************************
// *                                                                *
// *              cnstr_model::compare_values  methods              *
// *                                                                *
// ******************************************************************

cnstr_model::compare_values::compare_values(const MEDDLY::domain& D)
    : constraint(D)
{
}

// ******************************************************************

void cnstr_model::compare_values::add_pair(unsigned level, int value)
{
    add_dependency(level);
    cmplist.push_back( level_value(level, value) );

    for (unsigned i=cmplist.size(); i; ) {
        --i;
        if (0==i) return;
        if (cmplist[i].before(cmplist[i-1])) {
            cmplist[i].swap(cmplist[i-1]);
        } else {
            return;
        }
    }
}

// ******************************************************************

void cnstr_model::compare_values::build_edge(MEDDLY::dd_edge &r)
{
    using namespace MEDDLY;
    forest* mdd = r.getForest();

    //
    // This assumes the MDD is fully reduced.
    //
    MEDDLY_DCASSERT(mdd->isFullyReduced());

    const node_handle one  = mdd->handleForValue(true);
    node_handle root = 0;

    unpacked_node* U;
    edge_value ev;
    node_handle p;
    unsigned u=0;
    while (u < cmplist.size()) {
        const unsigned ul = cmplist[u].level;
        U = unpacked_node::newWritable(mdd, int(ul), FULL_ONLY);
        for (unsigned i=0; i<U->getSize(); i++) {
            U->setFull(i, mdd->linkNode(root));
        }
        // deal with all comparisons at this level
        for ( ; u < cmplist.size(); ++u) {
            if (cmplist[u].level != ul) break;
            mdd->unlinkNode(root);
            U->setFull(cmplist[u].value, one);
        } // for u
        mdd->createReducedNode(U, ev, p);
        MEDDLY_DCASSERT(ev.isVoid());
        mdd->unlinkNode(root);
        root = p;
    } // while u

    r.set(root);
}

// ******************************************************************

void cnstr_model::compare_values::show(MEDDLY::output &out) const
{
    if (0==cmplist.size()) {
        out << "false";
        return;
    }
    for (unsigned i=0; i<cmplist.size(); i++) {
        if (i) out << " v ";
        out << "(x_" << cmplist[i].level << " == " << cmplist[i].value << ")";
    }
}


// ******************************************************************
// *                                                                *
// *                cnstr_model::conjunction methods                *
// *                                                                *
// ******************************************************************

cnstr_model::conjunction::conjunction(const MEDDLY::domain& D)
    : constraint(D)
{
}

// ******************************************************************

void cnstr_model::conjunction::build_edge(MEDDLY::dd_edge &r)
{
    using namespace MEDDLY;
    forest* mdd = r.getForest();
    mdd->createConstant(true, r);

    for (unsigned i=0; i<terms.size(); i++) {
        dd_edge t(mdd);
        terms[i]->build_edge(t);
        apply(INTERSECTION, r, t, r);
    }
}

// ******************************************************************

void cnstr_model::conjunction::show(MEDDLY::output &out) const
{
    if (terms.size()<1) {
        out << "true";
        return;
    }
    if (1==terms.size()) {
        terms[0]->show(out);
        return;
    }
    for (unsigned i=0; i<terms.size(); i++) {
        if (i) out << " ^ ";
        out << "(";
        terms[i]->show(out);
        out << ")";
    }
}

// ******************************************************************
// *                                                                *
// *                cnstr_model::disjunction methods                *
// *                                                                *
// ******************************************************************

cnstr_model::disjunction::disjunction(const MEDDLY::domain& D)
    : constraint(D)
{
}

// ******************************************************************

void cnstr_model::disjunction::build_edge(MEDDLY::dd_edge &r)
{
    using namespace MEDDLY;
    forest* mdd = r.getForest();
    mdd->createConstant(true, r);

    for (unsigned i=0; i<terms.size(); i++) {
        dd_edge t(mdd);
        terms[i]->build_edge(t);
        apply(UNION, r, t, r);
    }
}

// ******************************************************************

void cnstr_model::disjunction::show(MEDDLY::output &out) const
{
    if (terms.size()<1) {
        out << "true";
        return;
    }
    if (1==terms.size()) {
        terms[0]->show(out);
        return;
    }
    for (unsigned i=0; i<terms.size(); i++) {
        if (i) out << " v ";
        out << "(";
        terms[i]->show(out);
        out << ")";
    }
}

// ******************************************************************
// *                                                                *
// *                                                                *
// *                      cnstr_model  methods                      *
// *                                                                *
// *                                                                *
// ******************************************************************

// ******************************************************************
// *                   cnstr_model public methods                   *
// ******************************************************************

cnstr_model::cnstr_model()
{
    D = nullptr;
    Fset = nullptr;

    // default options

    set_solve_method('a');
    set_garbage('m');
    displaysols = '0';
#ifdef HAVE_LIBGMP
    approx = false;
#else
    approx = true;
#endif
    verb = 1;
    file_set = nullptr;
    thresh = 333;
}

// ******************************************************************

cnstr_model::~cnstr_model()
{
}

// ******************************************************************

bool cnstr_model::process_arg(unsigned &i, const char** argv)
{
    if (nullptr == argv[i]) {
        return false;
    }
    if ('-' != argv[i][0]) {
        return false;
    }

#ifdef HAVE_LIBGMP
    if (0==strcmp(argv[i], "-approx")) {
        approx = true;
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-exact")) {
        approx = false;
        i++;
        return true;
    }
#endif

    //
    // Solution heuristics
    //

    if (0==strcmp(argv[i], "-acc")) {
        set_solve_method('a');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-dry")) {
        set_solve_method('d');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-fold")) {
        set_solve_method('f');
        i++;
        return true;
    }

    //
    // Solution tweaks
    //

    if (0==strcmp(argv[i], "-rev")) {
        reverse = true;
        i++;
        return true;
    }

    if ('t' == argv[i][1]) {
        // threshold size
        long T = atoi(argv[i]+2);
        if (T>=0) {
            ++i;
            thresh = T;
            return true;
        }
    }

    if ('v' == argv[i][1]) {
        // verbosity
        if ((argv[i][2] >= '0') && (argv[i][2] <= '9')) {
            verb = argv[i][2] - '0';
            i++;
            return true;
        }
        return false;
    }


    //
    // Garbage collection
    //
    if (0==strcmp(argv[i], "-ms")) {
        set_garbage('m');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-opt")) {
        set_garbage('o');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-pess")) {
        set_garbage('p');
        i++;
        return true;
    }

    //
    // Solutions to display
    //
    if (0==strcmp(argv[i], "-zero")) {
        displaysols='0';
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-one")) {
        displaysols='1';
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-all")) {
        displaysols='a';
        i++;
        return true;
    }

    //
    // File output
    //
    if (0==strcmp(argv[i], "-ws")) {
        i++;
        file_set = argv[i];
        i++;
        return true;
    }

    return false;
}

// ******************************************************************

void cnstr_model::show_usage(std::ostream &out, const char* arg0)
{
    using namespace HELP;

    show_synopsis(out, arg0, "[options]");

    show_section(out, "SOLUTION METHODS");
    show_switch(out, "-acc", "Accumulate constraints in order of level dependencies", 'a' == howsolve);
    show_switch(out, "-dry", "Dry run: don't accumulate constraints at all", 'd' == howsolve);
    show_switch(out, "-fold", "Fold constraints together in pairs", 'f' == howsolve);

    show_section(out, "SOLUTION PARAMETERS");

    show_switch(out, "-rev", "Reverse the constraint order", reverse);

    show_switch(out, "-tT", "Set the accumulate threshold to T. The default threshold is", thresh);
    show_switch(out, "-vL", "Set verbosity level. Range is 0 (super quiet) to 9 (super noisy). The default verbosity level is", unsigned(verb));

    show_section(out, "GARBAGE COLLECTION");
    show_switch(out, "-ms", "mark and sweep", 'm' == garbage);
    show_switch(out, "-opt", "optimistic reference counts", 'o' == garbage);
    show_switch(out, "-pess", "pessimistic reference counts", 'p' == garbage);

    show_section(out, "FILE OUTPUT");
    show_switch(out, "-ws file", "write the generated solution set (MDD) to file. Output filenames ending in .gz or .xz will be compressed");

    show_section(out, "DISPLAY SOLUTIONS");
    show_switch(out, "-zero", "Do not show any solutions", '0' == displaysols);
    show_switch(out, "-one",  "Show one of the solutions (if one exists)", '1' == displaysols);
    show_switch(out, "-all",  "Show all solutions", 'a' == displaysols);

#ifdef HAVE_LIBGMP
    show_section(out, "CARDINALITY");
    show_switch(out, "-approx", "approximate cardinalities", approx);
    show_switch(out, "-exact", "exact cardinalities", !approx);
#endif
    out << "\n";
}

// ******************************************************************

bool cnstr_model::find_solutions(MEDDLY::output &out, bool mddstats)
{
    using namespace MEDDLY;
    timer watch;

    if (reverse) {
        constraints.reverse();
    }

    if (verb>5) {
        out << "The model has the following constraints:\n";
        for (unsigned i=0; i<constraints.size(); i++) {
            out.put('#');
            out.put(i, 4);
            out.put(": ");
            constraints[i]->show(out);
            out.put('\n');
        }
    }
    if ('d' == howsolve) {
        out << "Dry run; quitting.\n";
        return false;
    }

    //
    // Policies. Might change from command line switches.
    //
    if (verb>0) out << "Building forests\n";
    policies pmdd(false);

    switch (garbage) {
        case 'm':
            if (verb>0) out << "    Using mark and sweep\n";
            pmdd.useReferenceCounts = false;
            break;

        case 'p':
            if (verb>0) out << "    Using pessimistic node deletion\n";
            pmdd.useReferenceCounts = true;
            pmdd.setPessimistic();
            break;

        default:
            if (verb>0) out << "    Using optimistic node deletion\n";
            pmdd.useReferenceCounts = true;
            pmdd.setOptimistic();
            break;
    }

    //
    // build forest
    //
    Fset =  forest::create(D, SET, range_type::BOOLEAN,
                edge_labeling::MULTI_TERMINAL, pmdd
            );

    //
    // start array of edges
    //
    std::vector <dd_edge*> A;
    if (verb>0) out << "Building individual constraints\n";
    watch.note_time();
    for (unsigned i=0; i<constraints.size(); i++) {
        dd_edge* c = new dd_edge(Fset);
        constraints[i]->build_edge(*c);
        A.push_back(c);
#ifdef DEBUG_CONSTRAINTS
        out << "Built constraint: ";
        constraints[i]->show(out);
        out << ":\n";
        c->showGraph(out);
        out << "\n";
#endif
    }
    watch.note_time();
    if (verb>1) {
        out << "    Individual constraints: " << watch.get_last_seconds()
            << " seconds\n";
        out.flush();
    }

    //
    // Solve
    //
    watch.note_time();
    out << "Performing " << A.size()-1 << " intersections";
    switch (howsolve) {
        case 'a':
            out << " using forward accumulation\n";
            out.flush();
            accumulate(out, A);
            break;

        case 'r':
            out << " using backward accumulation\n";
            out.flush();
            accumulate(out, A);
            break;

        case 'f':
            out << " using pairwise folding\n";
            out.flush();
            fold(out, A);
            break;

        default:
            throw "internal: unknown howsolve";
    }
    if (verb>0 && verb<4) out << '\n';
    out << "Done\n";
    watch.note_time();
    if (verb>1) {
        out << "    Intersections took " << watch.get_last_seconds()
            << " seconds\n"
            << "    Solution set uses "
            << A[0]->getNodeCount() << " nodes\n";
        out.flush();
    }

    //
    // Show cardinality
    //
    show_cardinality(out, *(A[0]), verb>1);

    //
    // Save to file
    //
    write_to_file(*(A[0]), file_set);

    //
    // Show solutions
    //
    if ('0' != displaysols && A[0]->getNode() != 0) {
        long c = 0;
        for (dd_edge::iterator I = A[0]->begin(); I; ++I) {
            ++c;
            out << "Solution ";
            out.put(c, 6);
            out << ": ";
            show_solution(out, *I);
            out << "\n";
            if ('1' == displaysols) break;
        } // for I
    }

    //
    // Show stats
    //
    if (mddstats) {
        printStats(out, Fset);
    }

    //
    // Cleanup
    //
    bool has_sols = A[0]->getNode() != 0;
    delete A[0];
    A[0] = nullptr;

    return has_sols;
}

// ******************************************************************

void cnstr_model::destroy_model()
{
    if (Fset) MEDDLY::forest::destroy(Fset);
}

// ******************************************************************
// protected methods
// ******************************************************************

bool cnstr_model::known_cardinality(double &) const
{
    return false;
}

// ******************************************************************

#ifdef HAVE_LIBGMP

bool cnstr_model::known_cardinality(mpz_t) const
{
    return false;
}

#endif

// ******************************************************************

void cnstr_model::show_cardinality(MEDDLY::output &out,
        const MEDDLY::dd_edge &e, bool with_timing)
{
    using namespace MEDDLY;
    timer watch;
    if (approx) {
        double card = 0;

        watch.note_time();
        apply(CARDINALITY, e, card);
        watch.note_time();

        out   << "Approximately ";
        out.put(card, 10, 6);
        out << " solutions\n";

        if (known_cardinality(card)) {
            out   << "(Expecting    ";
            out.put(card, 10, 6);
            out << " solutions)\n";
        }
    }
#ifdef HAVE_LIBGMP
    else {
        mpz_t card_mpz;
        mpz_init(card_mpz);
        watch.note_time();
        apply(CARDINALITY, e, card_mpz);
        watch.note_time();

        out << "Exactly    ";
        out.put_huge(card_mpz, true);
        out << " solutions\n";

        if (known_cardinality(card_mpz)) {
            out << "(Expecting ";
            out.put_huge(card_mpz, true);
            out << " solutions)\n";
        }

        mpz_clear(card_mpz);
    }
#endif
    if (with_timing) {
        out << "    cardinality operation took "
            << watch.get_last_seconds() << " seconds\n";
    }
    out.flush();
}

// ******************************************************************

void cnstr_model::show_solution(MEDDLY::output &out, const MEDDLY::minterm &mt)
    const
{
    mt.show(out);
}

// ******************************************************************

void cnstr_model::printStats(MEDDLY::output &out, const MEDDLY::forest* F)
{
    using namespace MEDDLY;
    if (F) {
        if (F->isEVPlus()) {
            out << "EV+";
        }
        if (F->isMultiTerminal()) {
            if (F->isRangeType(range_type::INTEGER)) {
                out << "MT";
            }
        }
        if (F->isForRelations()) {
            out << "MxD";
        } else {
            out << "MDD";
        }
        out << " stats:\n";
        F->reportStats(out, "\t",
            HUMAN_READABLE_MEMORY | BASIC_STATS
            | EXTRA_STATS
            | STORAGE_STATS
            // | STORAGE_DETAILED
            // | HOLE_MANAGER_STATS
            // | HOLE_MANAGER_DETAILED
        );
        out << "\n";
        out.flush();
    }
}

// ******************************************************************

void cnstr_model::write_to_file(const MEDDLY::dd_edge &who,
        const char* outfile) const
{
    if (!outfile) return;
    compressed_output writer(outfile);
    if (writer) {
        std::cout << "Writing solution MDD to " << outfile << "\n";
        D->write(writer.outstream());
        MEDDLY::mdd_writer mywriter(writer.outstream(), who.getForest());
        mywriter.writeRootEdge(who);
        mywriter.finish();
    } else {
        std::cout << "Couldn't write solution MDD to file " << outfile << "\n";
    }
}

// ******************************************************************
// private methods
// ******************************************************************

void cnstr_model::accumulate(MEDDLY::output &out,
        std::vector <MEDDLY::dd_edge*> &A) const
{
    using namespace MEDDLY;
    timer w;
    unsigned c=1;
    if (thresh) {
        if (verb>4) out << "    Accumulate until " << thresh << " nodes\n";
        unsigned base=0;
        for (unsigned i=1; i<A.size(); ++i) {
            if (!A[i]) continue;
            if (A[base]->getNodeCount() > thresh) {
                base = i;
                continue;
            }
            start_iter(out, c, base, i);
            w.note_time();

            apply(INTERSECTION, *A[base], *A[i], *A[base]);
            delete A[i];
            A[i] = nullptr;

            w.note_time();
            done_iter(out, w.get_last_seconds());
            ++c;
        } // for i
    } // if there's a threshold

    if (verb>4) out << "    Accumulate all constraints\n";
    for (unsigned i=1; i<A.size(); ++i) {
        if (!A[i]) continue;
        start_iter(out, c, 0, i);
        w.note_time();

        apply(INTERSECTION, *A[0], *A[i], *A[0]);
        delete A[i];
        A[i] = nullptr;

        w.note_time();
        done_iter(out, w.get_last_seconds());
        ++c;
    } // for i
}

// ******************************************************************

void cnstr_model::fold(MEDDLY::output &out,
        std::vector <MEDDLY::dd_edge*> &A) const
{
    using namespace MEDDLY;

    timer w;
    unsigned c=1;
    unsigned step=1;
    while (step < A.size()) {
        for (unsigned i=0; i<A.size(); i+=2*step) {
            if (i+step >= A.size()) break;

            start_iter(out, c, i, i+step);
            w.note_time();

            apply(INTERSECTION, *A[i], *A[i+step], *A[i]);
            delete A[i+step];
            A[i+step] = nullptr;

            w.note_time();
            done_iter(out, w.get_last_seconds());
            ++c;
        }
        step *= 2;
    }
}

