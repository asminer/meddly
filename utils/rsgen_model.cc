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

#include "utils/rsgen_model.h"
#include "utils/timer.h"
#include "utils/zstream.h"

#include <iomanip>

// #define DEBUG_UPDATE_SORT
// #define DEBUG_UPDATE_STRING
// #define DEBUG_EVENTS
// #define DEBUG_EVENT_BUILD
// #define DEBUG_GENERATE
// #define SHOW_MXD_FOREST
// #define WRITE_EVENTS
#define VALIDATE_CHECKPOINTS
// #define DEBUG_KRON_FIRE

// ******************************************************************

bool matches(const long adjust, const MEDDLY::minterm &morc,
        const MEDDLY::minterm &m)
{
    for (unsigned k=1; k <= m.getNumVars(); ++k) {
        if (morc.from(k) != m.from(k)) return false;
    }
    const MEDDLY::rangeval& mv = m.getValue();
    if (mv.isBoolean()) {
        return true;
    }
    if (mv.isInteger()) {
        return long(morc.getValue()) + adjust == long(mv);
    }
    throw "Unexpected state value type";
}

// ******************************************************************
//
// Add commas to long integer x
//
inline void show_node_count(long x)
{
    if (x<0) {
        std::cerr << "-";
        x = -x;
    } else {
        std::cerr << " ";
    }
    long grouping = 1000000000000L;
    char filler = ' ';
    while (grouping) {
        if (filler != ' ') {
            std::cerr << ",";
        } else {
            std::cerr << " ";
        }
        const long d = x / grouping;
        if (d) {
            if (d < 100) {
                std::cerr << filler;
            }
            if (d < 10) {
                std::cerr << filler;
            }
            std::cerr << d;
            x %= grouping;
            filler = '0';
        } else {
            std::cerr << filler << filler << filler;
        }
        grouping /= 1000;
    }
}


// ******************************************************************
//
// progress for BFS iterations
//

MEDDLY::forest* F_prog = nullptr;

void my_progress(unsigned iter, char st)
{
    static timer watch;
    if (' ' == st) {
        watch.note_time();
        std::cerr << "    Iter" << std::setw(6) << iter << ": ";
        return;
    }
    if (';' == st) {
        watch.note_time();
        std::cerr   << std::fixed
                    << std::setprecision(4)
                    << std::setw(12)
                    << watch.get_last_seconds()
                    << " sec";

        if (F_prog) {
            show_node_count(F_prog->getCurrentNumNodes());
            std::cerr << " nodes";

            unsigned long mem = F_prog->getCurrentMemoryUsed();
            unsigned units = 0;
            while (mem >= 1024) {
                mem /= 1024;
                ++units;
            }
            const char* uletters = " KMGTPEZYabcdefgh";
            std::cerr << std::setw(5) << mem << " " << uletters[units] << "bytes";
        }

        std::cerr << std::endl;
        return;
    }
    std::cerr << st << " ";
}

// ******************************************************************
// *                                                                *
// *                   rsgen_model::event methods                   *
// *                                                                *
// ******************************************************************

rsgen_model::event::event(const char* n)
{
    name = n;
    top_level = 0;
}

rsgen_model::event::~event()
{
}

// ******************************************************************
// *                                                                *
// *               rsgen_model::simple_event  methods               *
// *                                                                *
// ******************************************************************

rsgen_model::simple_event::simple_event(const char* n,
        const std::vector <level_axb> &_upd)
        : rsgen_model::event(n), updates(_upd)
{
    //
    // put update vector in order. using something like insertion sort
    //
    for (unsigned i=1; i<updates.size(); i++) {
        for (unsigned j=i; j; ) {
            --j;
            if (updates[j].before(updates[j+1])) break;
            updates[j].swap(updates[j+1]);
        }
    }
#ifdef DEBUG_UPDATE_SORT
    show();
#endif
    if (updates.size() > 0) {
        set_top(updates[updates.size()-1].level);
    }
}

// ******************************************************************

rsgen_model::simple_event::simple_event(const char* n, const char* pmstr)
        : rsgen_model::event(n)
{
    if (pmstr) {
        MEDDLY_DCASSERT('X' == pmstr[0]);
        unsigned u = 0;
        for (unsigned i=1; pmstr[i]; i++) {
            if (('+' == pmstr[i]) || ('-' == pmstr[i])) {
                u++;
            }
        }
        if (u) {
            updates.resize(u);
            u = 0;
            for (unsigned i=1; pmstr[i]; i++) {
                if ('.' == pmstr[i]) continue;
                const int delta = ('+' == pmstr[i]) ? 1 : -1;
#ifdef DEVELOPMENT_CODE
                updates.at(u).set(i, 1, delta);
#else
                updates[u].set(i, 1, delta);
#endif
                u++;
            }
        }
    }
#ifdef DEBUG_UPDATE_STRING
    show();
#endif
    if (updates.size() > 0) {
        set_top(updates[updates.size()-1].level);
    }
}

// ******************************************************************

bool rsgen_model::simple_event::fire(const MEDDLY::minterm &curr,
        MEDDLY::minterm &next)
{
    for (unsigned i=next.getNumVars(); i; i--) {
        next.setVar(i, curr.getVar(i));
    }
    for (unsigned u=0; u<updates.size(); u++) {
        const unsigned i = updates[u].level;
        next.setVar(i,
            updates[u].scale * curr.getVar(i) + updates[u].delta
        );
        if (next.getVar(i) < 0) return false;
    }
    return true;
}

// ******************************************************************

bool rsgen_model::simple_event::build_nsf(MEDDLY::dd_edge &R)
{
    using namespace MEDDLY;

#ifdef DEBUG_EVENTS
    std::cerr << "Building nsf for ";
    show();
#endif

    forest* mxd = R.getForest();

    node_handle root = mxd->handleForValue(true);
    unpacked_node* Uun;
    unpacked_node* Upr;
    edge_value ev;
    const bool IR = mxd->isIdentityReduced();
    int K = 0;
    for (unsigned u=0; u<updates.size(); u++) {
        int L = int(updates[u].level);
        root = mxd->makeIdentitiesTo(root, K, L-1, ~0);
        Uun = unpacked_node::newWritable(mxd, L, FULL_ONLY);
        for (unsigned i=0; i<Uun->getSize(); i++) {
            const int j = updates[u].scale * int(i) + updates[u].delta;
            if (j < 0 || j >= int(Uun->getSize())) {
                Uun->setFull(i, 0);
            } else if (unsigned(j)==i && IR) {
                Uun->setFull(i, mxd->linkNode(root));
            } else {
                // build singleton
                Upr = unpacked_node::newWritable(mxd, -L, 1, SPARSE_ONLY);
                Upr->setSparse(0, j, mxd->linkNode(root));
                node_handle h;
                mxd->createReducedNode(Upr, ev, h);
                MEDDLY_DCASSERT(ev.isVoid());
                Uun->setFull(i, h);
            }
        }
        mxd->unlinkNode(root);
        mxd->createReducedNode(Uun, ev, root);
        MEDDLY_DCASSERT(ev.isVoid());
        K = L;
    }
    root = mxd->makeIdentitiesTo(root, K, mxd->getNumVariables(), ~0);
    R.set(root);

#ifdef DEBUG_EVENTS
    ostream_output out(std::cerr);
    out << "Overall event:\n";
    R.show(out);
#endif

    return true;
}

// ******************************************************************

void rsgen_model::simple_event::show() const
{
    std::cerr << "Event ";
    if (get_name()) std::cerr << get_name() << " ";
    std::cerr << ": [";
    for (unsigned u=0; u<updates.size(); u++) {
        if (u) std::cerr << ", ";
        std::cerr << "(" << updates[u].level << ": *" << updates[u].scale;
        if (updates[u].delta < 0) {
            std::cerr << " " << updates[u].delta << ")";
        } else {
            std::cerr << " +" << updates[u].delta << ")";
        }
    }
    std::cerr << "]\n";
}

// ******************************************************************
// *                                                                *
// *                rsgen_model::kron_event  methods                *
// *                                                                *
// ******************************************************************

rsgen_model::kron_event::kron_event(const char* n,
        const std::vector <level_delta> &_upd)
        : rsgen_model::event(n), updates(_upd)
{
    //
    // put update vector in order. using something like insertion sort
    //
    for (unsigned i=1; i<updates.size(); i++) {
        for (unsigned j=i; j; ) {
            --j;
            if (updates[j].before(updates[j+1])) break;
            updates[j].swap(updates[j+1]);
        }
    }
#ifdef DEBUG_UPDATE_SORT
    show();
#endif
    if (updates.size() > 0) {
        set_top(updates[updates.size()-1].level);
    }
}

// ******************************************************************

bool rsgen_model::kron_event::fire(const MEDDLY::minterm &curr,
        MEDDLY::minterm &next)
{
    for (unsigned i=next.getNumVars(); i; i--) {
        next.setVar(i, curr.getVar(i));
    }
    unsigned u=0;
    while (u < updates.size()) {
        // process the next block of updates at the same level
        unsigned k = updates[u].level;
        bool updated = false;
#ifdef DEBUG_KRON_FIRE
        std::cerr << "    processing level " << k << " updates\n";
#endif
        for ( ; u < updates.size(); u++) {
            if (updates[u].level != k) break;
#ifdef DEBUG_KRON_FIRE
            std::cerr << "        from " << updates[u].fr_val << " ...";
#endif
            if (curr.getVar(k) == updates[u].fr_val) {
#ifdef DEBUG_KRON_FIRE
                std::cerr << "match!\n";
#endif
                next.setVar(k, updates[u].to_val);
                updated = true;
            }
#ifdef DEBUG_KRON_FIRE
            else {
                std::cerr << "no match\n";
            }
#endif
        }
        if (!updated) {
#ifdef DEBUG_KRON_FIRE
            std::cerr << "    no matches, disabled event\n";
#endif
            return false;
        }
    } // while
    return true;
}

// ******************************************************************

bool rsgen_model::kron_event::build_nsf(MEDDLY::dd_edge &R)
{
    using namespace MEDDLY;

#ifdef DEBUG_EVENTS
    std::cerr << "Building nsf for ";
    show();
#endif

    forest* mxd = R.getForest();

    node_handle root = mxd->handleForValue(true);
    unpacked_node* Uun;
    unpacked_node* Upr;
    edge_value ev;
    node_handle p;
    const bool IR = mxd->isIdentityReduced();
    int K = 0;

    unsigned u=0;
    while (u < updates.size()) {
        const unsigned ul = updates[u].level;
        const int L = int(ul);
        root = mxd->makeIdentitiesTo(root, K, L-1, ~0);
        Uun = unpacked_node::newWritable(mxd, L, FULL_ONLY);
        for (unsigned i=0; i<Uun->getSize(); i++) {
            Uun->setFull(i, 0);
        }
        // deal with all updates at this level
        for ( ; u < updates.size(); u++) {
            if (updates[u].level != ul) break;
            const int i = updates[u].fr_val;
            const int j = updates[u].to_val;
            if (IR && (i==j)) {
                // identity
                Uun->setFull(i, mxd->linkNode(root));
            } else {
                // build singleton
                Upr = unpacked_node::newWritable(mxd, -L, 1, SPARSE_ONLY);
                Upr->setSparse(0, j, mxd->linkNode(root));
                mxd->createReducedNode(Upr, ev, p);
                MEDDLY_DCASSERT(ev.isVoid());
                Uun->setFull(i, p);
            }
        } // for
        mxd->createReducedNode(Uun, ev, p);
        MEDDLY_DCASSERT(ev.isVoid());
        mxd->unlinkNode(root);
        root = p;
        K = L;
    } // while
    root = mxd->makeIdentitiesTo(root, K, mxd->getNumVariables(), ~0);
    R.set(root);

#ifdef DEBUG_EVENTS
    ostream_output out(std::cerr);
    out << "Overall event:\n";
    R.showGraph(out);
    out << "\n";
#endif

    return true;
}

// ******************************************************************

void rsgen_model::kron_event::show() const
{
    std::cerr << "Event ";
    if (get_name()) std::cerr << get_name() << " ";
    std::cerr << ": [";
    for (unsigned u=0; u<updates.size(); u++) {
        if (u) std::cerr << ", ";
        std::cerr << "(" << updates[u].level << ": " << updates[u].fr_val
                  << " -> " << updates[u].to_val << ")";
    }
    std::cerr << "]\n";
}

// ******************************************************************
// *                                                                *
// *                   rsgen_model public methods                   *
// *                                                                *
// ******************************************************************

rsgen_model::rsgen_model()
{
    D = nullptr;
    Fset = nullptr;
    Fmxd = nullptr;

    // default options

    set_set_type('b');
    set_gen_method('1');
    set_garbage('o');
    forwd = true;
#ifdef HAVE_LIBGMP
    approx = false;
#else
    approx = true;
#endif
    verb = 0;
    expl_batch = 1024;

    file_rel = nullptr;
    file_set = nullptr;
    check_dir = nullptr;

    allow_generation_types = true;
    allow_output_files = true;
}

// ******************************************************************

rsgen_model::~rsgen_model()
{
}

// ******************************************************************

bool rsgen_model::process_arg(unsigned &i, const char** argv)
{
    if (nullptr == argv[i]) {
        return false;
    }
    if ('-' != argv[i][0]) {
        return false;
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

    if (allow_generation_types) {
        //
        // What are we generating
        //
        if (0==strcmp(argv[i], "-evdist")) {
            set_set_type('+');
            i++;
            return true;
        }
        if (0==strcmp(argv[i], "-mtdist")) {
            set_set_type('i');
            i++;
            return true;
        }
        if (0==strcmp(argv[i], "-reach")) {
            set_set_type('b');
            i++;
            return true;
        }

        if (0==strcmp(argv[i], "-fwd")) {
            forwd = true;
            i++;
            return true;
        }
        if (0==strcmp(argv[i], "-bwd")) {
            forwd = false;
            i++;
            return true;
        }
    }

    //
    // Generation algorithms
    //

    if (0==strcmp(argv[i], "-exp")) {
        set_gen_method('x');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-eb")) {
        i++;
        if (argv[i]) {
            long x = atol(argv[i]);
            if (x>0) {
                expl_batch = unsigned(x);
            }
            i++;
        }
        return true;
    }
    if (0==strcmp(argv[i], "-front")) {
        set_gen_method('f');
        i++;
        check_dir = nullptr;
        return true;
    }
    if (0==strcmp(argv[i], "-trad")) {
        set_gen_method('t');
        i++;
        check_dir = nullptr;
        return true;
    }
    if (0==strcmp(argv[i], "-tradc")) {
        set_gen_method('t');
        i++;
        check_dir = argv[i];
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-dfs")) {
        set_gen_method('d');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-sat1")) {
        set_gen_method('1');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-sat2")) {
        set_gen_method('2');
        i++;
        return true;
    }
    if (0==strcmp(argv[i], "-sat3")) {
        set_gen_method('3');
        i++;
        return true;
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
    // File output
    //
    if (allow_output_files) {
        if (0==strcmp(argv[i], "-wr")) {
            i++;
            file_rel = argv[i];
            i++;
            return true;
        }
        if (0==strcmp(argv[i], "-ws")) {
            i++;
            file_set = argv[i];
            i++;
            return true;
        }
    }

    return false;
}

// ******************************************************************

void rsgen_model::show_usage(std::ostream &out, const char* arg0)
{
    using namespace HELP;

    show_synopsis(out, arg0, "[options]");

    if (allow_generation_types) {
        show_section(out, "GENERATION TYPES");
        show_switch(out, "-evdist", "build the distance function using EV+MDDs", '+' == set_type);
        show_switch(out, "-mtdist", "build the distance function using MTMDDs", 'i' == set_type);
        show_switch(out, "-reach", "build the reachability set", 'b' == set_type);
        out << "\n";
        show_switch(out, "-fwd", "use forward generation", forwd);
        show_switch(out, "-bwd", "use backward generation", !forwd);
    }

    show_section(out, "GENERATION METHODS");
    show_switch(out, "-exp", "use explicit generation (forward only)", 'x' == gen_method);
    show_switch(out, "-front", "use traditional iterations, with frontier", 'f' == gen_method);
    show_switch(out, "-trad", "use traditional iterations, without frontier", 't' == gen_method);
    show_switch(out, "-tradc dir", "-trad with checkpoints saved in directory dir");
    show_switch(out, "-dfs", "use default saturation (currently, -sat1)", 'd' == gen_method);
    show_switch(out, "-sat1", "Saturation v1, new implementation", '1' == gen_method);
    show_switch(out, "-sat2", "Saturation v2", '2' == gen_method);
    show_switch(out, "-sat3", "Saturation v3", '3' == gen_method);
    out << "\n";
    show_switch(out, "-eb N", "Set explicit batch size (default 1024)");
    show_switch(out, "-vL", "Set verbosity (0..9) for traditional (default 0)");

    show_section(out, "GARBAGE COLLECTION");
    show_switch(out, "-ms", "mark and sweep", 'm' == garbage);
    show_switch(out, "-opt", "optimistic reference counts", 'o' == garbage);
    show_switch(out, "-pess", "pessimistic reference counts", 'p' == garbage);
    if (allow_output_files) {
        show_section(out, "FILE OUTPUT");
        show_switch(out, "-wr file", "write the transition relation to file");
        show_switch(out, "-ws file", "write the generated set to file");
        out << "\n";
        show_switch(out, nullptr, "Output filenames ending in .gz or .xz will be compressed");
    }
#ifdef HAVE_LIBGMP
    show_section(out, "CARDINALITY");
    show_switch(out, "-approx", "approximate cardinalities", approx);
    show_switch(out, "-exact", "exact cardinalities", !approx);
#endif
    out << "\n";
}

// ******************************************************************

void rsgen_model::generate(MEDDLY::output &out, bool mxdstats, bool mddstats)
{
    using namespace MEDDLY;

    //
    // Policies. Might change from command line switches.
    //
    out << "Building forests\n";
    policies pmdd(false), pmxd(true);

    switch (garbage) {
        case 'm':
            out << "    Using mark and sweep\n";
            pmdd.useReferenceCounts = false;
            pmxd.useReferenceCounts = false;
            break;

        case 'p':
            out << "    Using pessimistic node deletion\n";
            pmdd.useReferenceCounts = true;
            pmxd.useReferenceCounts = true;
            pmdd.setPessimistic();
            pmxd.setPessimistic();
            break;

        default:
            out << "    Using optimistic node deletion\n";
            pmdd.useReferenceCounts = true;
            pmxd.useReferenceCounts = true;
            pmdd.setOptimistic();
            pmxd.setOptimistic();
            break;
    }

    //
    // build forests, even if we don't need them
    //

    switch (set_type) {
        case 'b':
            Fset =  forest::create(D, SET,
                    range_type::BOOLEAN,
                    edge_labeling::MULTI_TERMINAL,
                    pmdd
                );
            break;

        case 'i':
            Fset =  forest::create(D, SET,
                    range_type::INTEGER,
                    edge_labeling::MULTI_TERMINAL,
                    pmdd
                );
            break;

        case '+':
            Fset =  forest::create(D, SET,
                    range_type::INTEGER,
                    edge_labeling::EVPLUS,
                    pmdd
                );
            break;

        default:
            throw "internal: unknown set_type";
    }

    if (' ' != reltype) {
        Fmxd = forest::create(D, RELATION,
                    range_type::BOOLEAN,
                    edge_labeling::MULTI_TERMINAL,
                    pmxd
        );
    }

    //
    // build initial states
    //
    out << "Building initial\n";
    minterm_coll initial(1, Fset);
    build_initial(initial);
    dd_edge init_state(Fset);
    init_state.setLabel("initial");
    rangeval infty(range_special::PLUS_INFINITY, range_type::INTEGER);

    switch (set_type) {
        case 'i':
            for (unsigned i=0; i<initial.size(); i++) {
                initial.at(i).setValue(1);
            }
            initial.buildFunctionMax(0, init_state);
            break;

        case '+':
            for (unsigned i=0; i<initial.size(); i++) {
                initial.at(i).setValue(0);
            }
            initial.buildFunctionMin(infty, init_state);
            break;

        default:
            for (unsigned i=0; i<initial.size(); i++) {
                initial.at(i).setValue(true);
            }
            initial.buildFunctionMax(false, init_state);
    }

    //
    // build transition relation
    //
    timer watch;
    dd_edge nsf(Fmxd);
    watch.note_time();
    switch (reltype) {
        case 'm':   // monolithic
            out << "Building monolithic relation\n";
            build_monolithic(nsf);
            break;

        case ' ':   // no relation
            break;

        default:
            out << "Unknown relation type: '" << reltype << "'\n";
            throw "internal error";
    };
    out.flush();
    watch.note_time();
    if (Fmxd) {
        out   << "Next-state function construction took "
              << watch.get_last_seconds() << " seconds\n";
        out << "MxD for relation requires "
            << nsf.getNodeCount() << " nodes\n";
        out.flush();
        write_to_file("relation", nsf, file_rel);
    }

    //
    // Set progress updates according to verbosity
    //
    F_prog = (verb>1) ? Fset : nullptr;

    //
    // build reachset / distance
    //
    dd_edge reachable(Fset);
    reachable.setLabel((set_type != 'b') ? "distfunc" : "reachset");
    watch.note_time();
    binary_operation* rsgen = nullptr;
    out << "Building " << get_direction() << " " << get_set_name();
    switch (gen_method) {
        case 't':
            out << " using traditional algorithm (no frontier)\n";
            out.flush();
            if (check_dir) {
                trad_with_checkpoints(nsf, init_state, reachable);
            } else {
                rsgen = build(REACHABLE_TRAD_NOFS(forwd), Fset, Fmxd, Fset);
                if (verb) rsgen->setProgressNotifier(my_progress);
                rsgen->compute(init_state, nsf, reachable);
            }
            break;

        case 'f':
            if (set_type != 'b') {
                throw "Cannot use traditional with frontier for distance";
            }
            out   << " using traditional algorithm (with frontier)\n";
            out.flush();
            rsgen = build(REACHABLE_TRAD_FS(forwd), Fset, Fmxd, Fset);
            if (verb) rsgen->setProgressNotifier(my_progress);
            rsgen->compute(init_state, nsf, reachable);
            break;

        case 'd':
            out << " using default saturation\n";
            out.flush();
            apply(REACHABLE_SATUR(forwd), init_state, nsf, reachable);
            break;

        case '1':
        case '2':
        case '3':
            out << " using saturation v" << gen_method << "\n";
            out.flush();
            apply(REACHABLE_SATUR(forwd, gen_method - '0'),
                    init_state, nsf, reachable);
            break;


        case 'x':
            out << " using explicit generation\n";
            out << "    using batch size " << expl_batch << "\n";
            out.flush();
            gen_explicit(init_state, reachable);
            break;

            /*
            case 'k':
            case 's':
                cout << "Building reachability set using saturation, relation";
                if ('k'==gen_method)  cout << " by levels" << endl;
                else              cout << " by events" << endl;
                sat = SATURATION_FORWARD(mdd, ensf, mdd);
                if (0==sat) {
                    throw error(error::INVALID_OPERATION, __FILE__, __LINE__);
                }
                sat->compute(init_state, reachable);
                break;
                */

        default:
            out << "Error - unknown method '" << gen_method << "'\n";
            exit(2);
    };
    watch.note_time();
    out << "Done\n"
        << get_Set_name() << " construction took "
        << watch.get_last_seconds() << " seconds\n"
        << get_Set_name() << " uses "
        << reachable.getNodeCount() << " nodes\n";
    out.flush();

    after_generation(out, reachable);

    write_to_file(get_set_name(), reachable, file_set);

    if (mxdstats || mddstats) {
        out << "\n============================================================\n\n";
    }

    if (mxdstats) {
        printStats(out, Fmxd);
    }
    if (mddstats) {
        printStats(out, Fset);
    }
}

// ******************************************************************

bool rsgen_model::find_shortest(const MEDDLY::dd_edge &df,
                const MEDDLY::minterm &ts,
                std::vector<MEDDLY::minterm> &slist,
                std::vector<event*> &elist)
{
    using namespace MEDDLY;

    //
    // Get distance for the given state
    // If infinity, return immediately as unreachable
    //
    rangeval dist;
    df.evaluate(ts, dist);
    if (dist.isPlusInfinity()) return false;

    //
    // Build relation for each event
    //
    if (!Fmxd) {
        Fmxd = forest::create(D, RELATION,
                    range_type::BOOLEAN,
                    edge_labeling::MULTI_TERMINAL
        );
    }
    std::vector <MEDDLY::dd_edge> Re(events.size());
    for (unsigned i=0; i<events.size(); i++) {
        Re[i].attach(Fmxd);
        events[i]->build_nsf(Re[i]);
    }

    //
    // Build a forest for states
    //
    forest* Fstate = forest::create(D, SET,
            range_type::BOOLEAN,
            edge_labeling::MULTI_TERMINAL
    );

    //
    // Set up
    //
    slist.resize(long(dist)+1);
    slist[long(dist)].setFrom(ts);
    elist.resize(long(dist));

    //
    // Search backwards:
    // Find an event that, when fired backwards from state,
    // will reach a state with distance d-1.
    //
    for (long d = long(dist); d>0; --d) {
        dd_edge state(Fstate);
        slist[d].setValue(true);
        slist[d].buildFunction(false, state);
        dd_edge prev(Fstate);
        bool found = false;
        for (unsigned e=0; e<Re.size(); e++) {
            apply(PRE_IMAGE, state, Re[e], prev);
            // explicitly check if any have distance d-1
            for (dd_edge::iterator I = prev.begin(); I; ++I) {
                rangeval pd;
                df.evaluate(*I, pd);
                if (pd.isNormal()) {
                    if (d-1 == long(pd)) {
                        found = true;
                        slist[d-1].setFrom(*I);
                        elist[d-1] = events[e];
                        break;
                    }
                }
            } // for I
            if (found) break;
        }
        if (!found) {
            throw "No previous state found?";
        }
    } // for d


    //
    // Cleanup
    //
    forest::destroy(Fstate);
    return true;
}

// ******************************************************************

void rsgen_model::build_monolithic(MEDDLY::dd_edge &R)
{
#ifdef SHOW_MXD_FOREST
    MEDDLY::ostream_output out(std::cerr);
#endif
    MEDDLY::forest* mxd = R.getForest();
    mxd->createConstant(false, R);
    MEDDLY::dd_edge Re(mxd);
    for (unsigned e=0; e<events.size(); e++) {
        if (events[e]) {
            events[e]->build_nsf(Re);
#ifdef SHOW_MXD_FOREST
            out << "Event #" << e << ": " << Re << "\n";
#endif
            R += Re;
        }
    }
    Re.set(0);
#ifdef SHOW_MXD_FOREST
    out << "Monolithic relation: " << R << "\n";
    out << "Complete forest:\n";
    mxd->dump(out, ~0);
#endif
    R.setLabel("nsf-monolithic");
}

// ******************************************************************

void rsgen_model::after_generation(MEDDLY::output &out,
        const MEDDLY::dd_edge &e)
{
    if ('b' == get_set_type()) {
        show_cardinality(out, e);
    }
}

// ******************************************************************

void rsgen_model::destroy_model()
{
    MEDDLY::forest::destroy(Fmxd);
    MEDDLY::forest::destroy(Fset);
    MEDDLY::domain::destroy(D);
}

// ******************************************************************
// *                                                                *
// *                 rsgen_model  protected methods                 *
// *                                                                *
// ******************************************************************

void rsgen_model::gen_explicit(const MEDDLY::dd_edge &init,
        MEDDLY::dd_edge &RS)
{
    using namespace MEDDLY;

    if (!forwd) {
        throw "can't run explicit generation backwards";
    }

#ifdef DEBUG_GENERATE
    ostream_output out(std::cerr);
#endif

    // initialize batch memory
    rangeval infty(range_special::PLUS_INFINITY, range_type::INTEGER);
    minterm_coll minterms(expl_batch, Fset);

    dd_edge unexplored(Fset);
    dd_edge explored(init);
    dd_edge batch(Fset);
    dd_edge one(Fset);
    if ('i' == set_type) {
        Fset->createConstant(1, one);
    }
    dd_edge::iterator I(explored);
    RS = init;  // add initial state(s)
    for (;;) {
        switch (set_type) {
            case '+':
                Fset->createConstant(infty, unexplored);
                break;

            case 'i':
                Fset->createConstant(0, unexplored);
                break;

            default:
                Fset->createConstant(false, unexplored);
                break;
        }
#ifdef DEBUG_GENERATE
        // out << "Explore batch:\n";
        // explored.showGraph(out);
#endif
        I.restart(explored);
        if (!I) break;  // done exploring!
        for (; I; ++I) {
#ifdef DEBUG_GENERATE
            out << "Exploring state: ";
            (*I).show(out);
            out << "\n";
#endif
            // what's enabled
            for (unsigned e=0; e<events.size(); e++) {
                if (!events[e]) continue;
                if (!events[e]->fire(*I, minterms.unused())) continue;
                switch (set_type) {
                    case '+':
                        minterms.unused().setValue(1+int((*I).getValue()));
                        break;

                    case 'i':
                        minterms.unused().setValue(1+int((*I).getValue()));
                        break;

                    default:
                        minterms.unused().setValue(true);
                }
#ifdef DEBUG_GENERATE
                if (events[e]->get_name()) {
                    out << "  -- (event " << events[e]->get_name() << ") --> ";
                } else {
                    out << "  -- (event " << e << ") --> ";
                }
                minterms.unused().show(out);
                out << "\n";
#endif

                // Have we seen this already in the RS
                rangeval seen;
                RS.evaluate(minterms.unused(), seen);
                switch (set_type) {
                    case '+':
                        if (!seen.isPlusInfinity()) continue;
                        break;

                    case 'i':
                        if (long(seen)>0) continue;
                        break;

                    default:
                        if (seen) continue;
                }

                minterms.pushUnused();
                if (minterms.size() >= expl_batch) {
                    // Buffer is full; flush it
                    switch (set_type) {
                        case '+':
                            minterms.buildFunctionMin(infty, batch);
                            apply(MINIMUM, unexplored, batch, unexplored);
                            apply(MINIMUM, RS, batch, RS);
                            break;

                        case 'i':
                            minterms.buildFunctionMin(0, batch);
                            // ^ not sure about Max or Min here
                            apply(DIST_MIN, unexplored, batch, unexplored);
                            apply(DIST_MIN, RS, batch, RS);
                            break;

                        default:
                            minterms.buildFunctionMax(false, batch);
                            apply(UNION, unexplored, batch, unexplored);
                            apply(UNION, RS, batch, RS);
                    }
                    minterms.clear();
                }
            } // for e
        } // for I

        // explored is empty.
        // Flush the buffer
        if (minterms.size()) {
            switch (set_type) {
                case '+':
                    minterms.buildFunctionMin(infty, batch);
                    apply(MINIMUM, unexplored, batch, unexplored);
                    apply(MINIMUM, RS, batch, RS);
                    break;

                case 'i':
                    minterms.buildFunctionMin(0, batch);
                    // ^ not sure about Max or Min here
                    apply(DIST_MIN, unexplored, batch, unexplored);
                    apply(DIST_MIN, RS, batch, RS);
                    break;

                default:
                    minterms.buildFunctionMax(false, batch);
                    apply(UNION, unexplored, batch, unexplored);
                    apply(UNION, RS, batch, RS);
            }
            minterms.clear();
        }

        explored = unexplored;
    } // infinite loop
}

// ******************************************************************

bool rsgen_model::known_cardinality(double &) const
{
    return false;
}

// ******************************************************************

#ifdef HAVE_LIBGMP

bool rsgen_model::known_cardinality(mpz_t) const
{
    return false;
}

#endif

// ******************************************************************

void rsgen_model::show_cardinality(MEDDLY::output &out,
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
        out << " reachable states\n";

        if (known_cardinality(card)) {
            out   << "(Expecting    ";
            out.put(card, 10, 6);
            out << " states)\n";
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
        out << " reachable states\n";

        if (known_cardinality(card_mpz)) {
            out << "(Expecting ";
            out.put_huge(card_mpz, true);
            out << " states)\n";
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

void rsgen_model::printStats(MEDDLY::output &out, const MEDDLY::forest* F)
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

void rsgen_model::write_to_file(const char* what,
        const MEDDLY::dd_edge &who, const char* outfile)
{
    if (!outfile) return;
    compressed_output writer(outfile);
    if (writer) {
        std::cout << "Writing " << what << " to " << outfile << "\n";
        D->write(writer.outstream());
        MEDDLY::mdd_writer mywriter(writer.outstream(), who.getForest());
        mywriter.writeRootEdge(who);
        mywriter.finish();
    } else {
        std::cout << "Couldn't write to file " << outfile << " for " << what << "\n";
    }
}

// ******************************************************************

void rsgen_model::trad_with_checkpoints(const MEDDLY::dd_edge &relation,
        const MEDDLY::dd_edge &initial, MEDDLY::dd_edge &reachable)
{
    using namespace MEDDLY;

    //
    // Determine next checkpoint to compute
    //
    unsigned next = 0;
    for (; ; ++next) {
        std::ifstream f(chkpt_path(next));
        if (!f.good()) break;
    }

    if (0==next) {
        std::cout << "No checkpoints found\n";
        apply(COPY, initial, reachable);
        write_checkpoint(0, reachable);
#ifdef VALIDATE_CHECKPOINTS
        validate_checkpoint(0, reachable);
#endif

    } else {
        --next;
        std::cout << "Restoring from checkpoint " << chkpt_path(next) << "\n";
        read_checkpoint(next, reachable);
    }


    do {
        ++next;
        if (verb) my_progress(next, ' ');

        //
        // Compute next states
        //
        dd_edge step(reachable);
        if (forwd) {
            apply(POST_IMAGE, reachable, relation, step);
        } else {
            apply(PRE_IMAGE, reachable, relation, step);
        }
        if (verb) my_progress(next, 'N');

        //
        // Union with reachable
        //
        switch (set_type) {
            case '+':
                apply(MINIMUM, reachable, step, step);
                break;

            case 'i':
                apply(DIST_MIN, reachable, step, step);
                break;

            default:
                apply(UNION, reachable, step, step);
        }

        if (verb) my_progress(next, ';');

        if (step == reachable) break;
        reachable = step;

        //
        // Write to checkpoint file
        //
        write_checkpoint(next, reachable);

#ifdef VALIDATE_CHECKPOINTS
        validate_checkpoint(next, reachable);
#endif

    } while(true);

}

// ******************************************************************

void rsgen_model::write_oracle(MEDDLY::output &out, const MEDDLY::dd_edge &e)
    const
{
    out << "oracle\n";
    write_oracle_header(out);
    for (MEDDLY::dd_edge::iterator i = e.begin(); i; ++i)
    {
        (*i).write(out);
        out.put('\n');
    }
    out << "elcaro\n";
}

// ******************************************************************

void rsgen_model::read_oracle(MEDDLY::input &inf, MEDDLY::minterm_coll &mtc)
    const
{
    inf.stripWS();
    inf.consumeKeyword("oracle");
    read_oracle_header(inf);
    for (;;) {
        inf.stripWS();
        if ('[' != inf.next_char()) break;

        mtc.unused().read(inf);
        mtc.pushUnused();
        mtc.expandIfNecessary();
    }
    inf.consumeKeyword("elcaro");
}

// ******************************************************************

void rsgen_model::read_oracle(MEDDLY::input &inf, MEDDLY::minterm_coll &mtc,
        MEDDLY::rangeval val) const
{
    inf.stripWS();
    inf.consumeKeyword("oracle");
    read_oracle_header(inf);
    for (;;) {
        inf.stripWS();
        if ('[' != inf.next_char()) break;

        mtc.unused().read(inf);

        if (val == mtc.unused().getValue()) {
            mtc.pushUnused();
            mtc.expandIfNecessary();
        }
    }
    inf.consumeKeyword("elcaro");
}

// ******************************************************************

void rsgen_model::verify_oracle(MEDDLY::output &out, std::istream &inf,
        const MEDDLY::dd_edge &reachable)
{
    MEDDLY::istream_input minf(inf);
    MEDDLY::minterm_coll MC(16, reachable.getForest());
    read_oracle(minf, MC);

    out << "Verifying against oracle\n";

    long c = 0; // state counter
    long adjust = 0;
    if ('i' == get_set_type()) {
        // need to add one (for efficient enumeration)
        // for integer multi-terminal distances
        // MEDDLY::user_unary_factory plus1("distadjust", distance_adjust);
        // apply(plus1, reachable, reachable);
        adjust = 1;
    }

    for (MEDDLY::dd_edge::iterator i = reachable.begin(); i; ++i)
    {
        if (!matches( adjust, MC.at(c), *i)) {
            out << "\tMarking #" << c << " mismatched\n";
            out << "\tOracle: ";
            MC.at(c).show(out);
            out << "\n";
            out << "\tOurs  : ";
            (*i).show(out);
            out << "\n";
            throw "mismatch";
        }
        c++;
    } // for loop

    if (c < MC.size()) {
        out << "\tNot enough markings!\n";
        throw "mismatch";
    }

    out << "\tperfect match!\n";
}

// ******************************************************************

void rsgen_model::verify_set(MEDDLY::output &out,
        const MEDDLY::minterm_coll &MC, const MEDDLY::dd_edge &reachable) const
{
    long c = 0; // state counter

    for (MEDDLY::dd_edge::iterator i = reachable.begin(); i; ++i)
    {
        if (!matches( 0, MC.at(c), *i)) {
            out << "\tMarking #" << c << " mismatched\n";
            out << "\tOracle: ";
            MC.at(c).show(out);
            out << "\n";
            out << "\tOurs  : ";
            (*i).show(out);
            out << "\n";
            throw "mismatch";
        }
        c++;
    } // for loop

    if (c < MC.size()) {
        out << "\tNot enough markings!\n";
        throw "mismatch";
    }
}

// ******************************************************************

void rsgen_model::write_oracle_header(MEDDLY::output &out) const
{
    if (forwd)  out << "forward\n";
    else        out << "backward\n";
}

// ******************************************************************

void rsgen_model::read_oracle_header(MEDDLY::input &inf) const
{
    inf.stripWS();
    if (forwd)  inf.consumeKeyword("forward");
    else        inf.consumeKeyword("backward");
}

// ******************************************************************
// *                                                                *
// *                  rsgen_model  private methods                  *
// *                                                                *
// ******************************************************************

const char* rsgen_model::chkpt_path(unsigned iter) const
{
    if (!check_dir) {
        throw "no checkpoint directory";
    }
    static char pathname[512];
    snprintf(pathname, 512, "%s/chk.%03d.txt.xz", check_dir, iter);
    return pathname;
}

// ******************************************************************

void rsgen_model::write_checkpoint(unsigned iter, const MEDDLY::dd_edge &e)
    const
{
    const char* pathname = chkpt_path(iter);
    if (verb>2) {
        std::cerr << "            writing    checkpoint " << pathname << " ";
    }
    compressed_output cpout(pathname);
    if (!cpout) {
        if (verb>2) {
            std::cerr << "couldn't write\n";
        }
        return;
    }
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }

    D->write(cpout.outstream());
    MEDDLY::mdd_writer mywriter(cpout.outstream(), Fset);
    mywriter.writeRootEdge(e);
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }
    mywriter.finish();
    if (verb>2) {
        std::cerr << " written!" << std::endl;
    }
}

// ******************************************************************

void rsgen_model::read_checkpoint(unsigned iter, MEDDLY::dd_edge &e) const
{
    const char* pathname = chkpt_path(iter);
    if (verb>2) {
        std::cerr << "            restoring  checkpoint " << pathname << " ";
    }
    compressed_input cpin(pathname);
    if (!cpin) {
        std::cerr << "couldn't read\n";
        throw "checkpoint restore error: couldn't read";
    }
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }

    D->verify(cpin.instream());
    MEDDLY::mdd_reader myreader(cpin.instream(), Fset);
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }
    e = myreader.getRoot(0);
    if (verb>2) {
        std::cerr << " restored!\n";
        std::cerr << "\t\troot pointer to " << e.getNodeCount() << " nodes\n";
    }
}

// ******************************************************************

void rsgen_model::validate_checkpoint(unsigned iter, const MEDDLY::dd_edge &e)
    const
{
    const char* pathname = chkpt_path(iter);
    if (verb>2) {
        std::cerr << "            validating checkpoint " << pathname << " ";
    }
    compressed_input cpin(pathname);
    if (!cpin) {
        std::cerr << "couldn't read\n";
        throw "checkpoint restore error: couldn't read";
    }
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }

    D->verify(cpin.instream());
    MEDDLY::mdd_verifier myverify(cpin.instream(), Fset);
    myverify.verifyRootEdge(e);
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }
    myverify.finish();
    if (verb>2) {
        std::cerr << " validated!" << std::endl;
    }

    if (verb>2) {
        std::cerr << "            confirming checkpoint " << pathname << " ";
    }
    compressed_input cpin2(pathname);
    if (!cpin) {
        std::cerr << "couldn't read\n";
        throw "checkpoint restore error: couldn't read";
    }
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }

    D->verify(cpin2.instream());
    MEDDLY::mdd_reader myreader(cpin2.instream(), Fset);
    if (verb>2) {
        std::cerr << ".";
        std::cerr.flush();
    }

    if (myreader.getRoot(0) != e) {
        if (verb>2) {
            std::cerr << " MISMATCH!\n";
        }
        throw "checkpoint mismatch";
    } else {
        if (verb>2) {
            std::cerr << " confirmed!\n";
        }
    }
}

