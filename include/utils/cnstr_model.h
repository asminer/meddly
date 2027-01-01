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

#ifndef CNSTR_MODEL_H
#define CNSTR_MODEL_H

#include "meddly/meddly.h"
#include "utils/help.h"

/**
    Other constraint types to add:

        (1) user-defined on a pair of variables x_i, x_j:
            provides function f, where f(x_i, x_j) is true/false

        (2) linear sum
                x_i + x_j + x_k + ... >< c
            for any comparison ><:
                ==, !=, <, <=, >, >=

        (3) weighted linear sum
                a_i x_i + a_j x_j + a_k x_k + ...  >< c
            for any comparison ><:
                ==, !=, <, <=, >, >=
            this subsumes x_i >< x_j + delta


        We need (2) for queen cover (to limit solutions to Q queens)
 */

/**
    Class for a "model" to help coordinate the various
    constraint problem examples.
 */
class cnstr_model {
    public:
        struct level_value {
                unsigned level;
                int value;
            public:
                level_value(unsigned lvl, int val) {
                    MEDDLY_DCASSERT(lvl > 0);
                    MEDDLY_DCASSERT(val >= 0);
                    level = lvl;
                    value = val;
                }
                inline void swap (level_value &x) {
                    unsigned k = level;
                    level = x.level;
                    x.level = k;
                    int tmp = value;
                    value = x.value;
                    x.value = tmp;
                }
                inline bool before(const level_value &x) {
                    if (level < x.level) return true;
                    if (level > x.level) return false;
                    return value < x.value;
                }
        };
    public:
        enum class comparison {
            EQ,
            NE,
            LT,
            LE,
            GT,
            GE
        };
    public:
        class constraint {
            protected:
                std::vector <bool> depends;
            public:
                /**
                    Base class constructor.
                        @param  D   Domain; needed to initialize depends array.
                 */
                constraint(const MEDDLY::domain& D);
                virtual ~constraint();

                /**
                    Build the function for this constraint,
                    that returns true iff the constraint holds.
                */
                virtual void build_edge(MEDDLY::dd_edge &r) = 0;

                /**
                    Show the constraint.
                */
                virtual void show(MEDDLY::output &out) const = 0;

                /**
                    Show the dependencies, as a vector.
                */
                void show_deps(MEDDLY::output &out) const;

                /**
                    Return true iff this < C,
                    using dependencies to determine the order.
                 */
                bool deps_less_than(const constraint* C) const;

                /**
                    Return true if this == C,
                    using dependencies to determine the order.
                */
                bool deps_equal(const constraint* C) const;

                inline void add_dependency(unsigned k) {
                    MEDDLY_DCASSERT(k>0);
                    depends[k-1] = true;
                }
                inline void add_dependencies(const constraint* c) {
                    if (!c) return;
                    for (unsigned i=0; i<c->depends.size(); i++) {
                        depends[i] = depends[i] || c->depends[i];
                    }
                }

        }; // class constraint
    public:
        class sorted_constraints {
                std::vector <constraint*> list;
            public:
                inline void add(constraint *c) {
                    if (c) _add(c);
                }
                inline constraint* operator[](unsigned i) {
#ifdef DEVELOPMENT_CODE
                    return list.at(i);
#else
                    return list[i];
#endif
                }
                inline const constraint* operator[](unsigned i) const {
#ifdef DEVELOPMENT_CODE
                    return list.at(i);
#else
                    return list[i];
#endif
                }
                inline size_t size() const {
                    return list.size();
                }

                void reverse();
            private:
                void _add(constraint *c);
        };
    public:
        class compare_two_vars : public constraint {
                unsigned v1;
                unsigned v2;
                int delta;
                comparison cmp;
            public:
                /**
                    The constraint is
                        v1 <c> v2 + d
                    where <c> is a comparison operation.
                 */
                compare_two_vars(const MEDDLY::domain& D, unsigned v1,
                        comparison c, unsigned v2, int d);

                virtual void build_edge(MEDDLY::dd_edge &r);
                virtual void show(MEDDLY::output &out) const;

            private:
                inline bool eval(unsigned val1, unsigned val2) const {
                    int i1 = int(val1);
                    int i2 = int(val2);

                    switch (cmp) {
                        case comparison::EQ:    return i1 == (i2 + delta);
                        case comparison::NE:    return i1 != (i2 + delta);
                        case comparison::LT:    return i1 <  (i2 + delta);
                        case comparison::LE:    return i1 <= (i2 + delta);
                        case comparison::GT:    return i1 >  (i2 + delta);
                        case comparison::GE:    return i1 >= (i2 + delta);
                        default:                throw "bad comparison";
                    }
                }

        };
    public:
        class compare_values : public constraint {
                std::vector <level_value> cmplist;
            public:
                /**
                    Create a constraint that compares variables to values.
                    If any of the variables equals the corresponding value,
                    the constraint is satisfied.
                 */
                compare_values(const MEDDLY::domain& D);

                /// Add a level, value pair to the constraint.
                void add_pair(unsigned level, int value);

                virtual void build_edge(MEDDLY::dd_edge &r);
                virtual void show(MEDDLY::output &out) const;
        };
    public:
        class conjunction : public constraint {
                sorted_constraints terms;
            public:
                conjunction(const MEDDLY::domain& D);

                inline void add_term(constraint* c) {
                    if (c) {
                        terms.add(c);
                        add_dependencies(c);
                    }
                }

                virtual void build_edge(MEDDLY::dd_edge &r);
                virtual void show(MEDDLY::output &out) const;
        };
    public:
        class disjunction : public constraint {
                sorted_constraints terms;
            public:
                disjunction(const MEDDLY::domain& D);

                inline void add_term(constraint* c) {
                    if (c) {
                        terms.add(c);
                        add_dependencies(c);
                    }
                }

                virtual void build_edge(MEDDLY::dd_edge &r);
                virtual void show(MEDDLY::output &out) const;
        };
    public:
        cnstr_model();
        virtual ~cnstr_model();

        /**
            Process command line argument i,
            including any parameters that it takes.
                @param  i       Argument to process. Will be updated.
                @param  argv    Entire argument list.

                @return true,   if we processed the argument
                        false,  if we don't know how to process the argument.
        */
        virtual bool process_arg(unsigned &i, const char** argv);

        /**
            Show all command line switches that we know about.
                @param  out     Stream to write to
                @param  arg0    Executable name to show usage,
                                or nullptr to not show usage.
        */
        virtual void show_usage(std::ostream &out, const char* arg0 = nullptr);

        /**
            Build the model.
            This will be called after we have processed all
            command line arguments with process_arg.

            This should, among other things,
                build the domain and call set_domain(),
                build the constraints and call add_constraint() on each.

            @param  out     Stream to write to
            @param  verb    Verbosity level (0 for quiet).

            @return true on success, false on error
                    (assumed to be bad parameters, so
                    we will then display usage info).
        */
        virtual bool build_model(MEDDLY::output &out) = 0;

        /**
            Build the set of solutions.
            Combines constraints and maybe display a solution,
            as dictated by the command line switches.

                @param  out         Output stream
                @param  mddstats    Show (EV+)MDD stats?

                @return true        If there was at least one solution
        */
        bool find_solutions(MEDDLY::output &out, bool mddstats);

        /**
            Tear down the model.
            Allows us to then cal build_model() again after
            adjusting any model instance parameters.
            Children classes may override this, but should call
            the parent's method also.
        */
        virtual void destroy_model();

    protected:
        inline void set_domain(MEDDLY::domain* d) {
            MEDDLY_DCASSERT(d);
            MEDDLY_DCASSERT(!D);
            D = d;
        }

        inline MEDDLY::domain* get_domain() const {
            return D;
        }

        inline void add_constraint(constraint* c) {
            if (c) constraints.add(c);
        }

        /**
            Get the theoretical number of solutions.
                @param  card    Store the result here
                @return true    IFF we can determine this.
            The default behavior is to simply return false.
        */
        virtual bool known_cardinality(double &card) const;

#ifdef HAVE_LIBGMP
        virtual bool known_cardinality(mpz_t card) const;
#endif

        void show_cardinality(MEDDLY::output &out, const MEDDLY::dd_edge &e,
                bool with_timing=true);

        /**
            Display a solution.
            Derived classes should probably override this;
            the default behavior is to simply dump out the minterm.

                @param  out     Output stream
                @param  mt      One of the solutions, as a minterm.
        */
        virtual void show_solution(MEDDLY::output &out,
                const MEDDLY::minterm &mt) const;

        static void printStats(MEDDLY::output &out, const MEDDLY::forest* F);

        void write_to_file(const MEDDLY::dd_edge &e, const char* outf) const;

    protected:  // set defaults for command-line switches
        inline char get_solve_method() const {
            return howsolve;
        }
        inline void set_solve_method(char hs) {
            howsolve = hs;
        }
        inline char get_garbage() const {
            return garbage;
        }
        inline void set_garbage(char g) {
            garbage = g;
        }

        inline void default_approx() {
            approx = true;
        }
        inline void default_exact() {
            approx = false;
        }
        inline bool approx_cardinality() const {
            return approx;
        }
        inline void set_threshold(unsigned t) {
            thresh = t;
        }

    private:
        inline void start_iter(MEDDLY::output &out, unsigned ino,
                unsigned acc, unsigned term) const
        {
            if (0==verb) return;
            if (verb >= 4) {
                out << "    Iter";
                out.put(ino, 6);
                out << ": ";
                out.put(acc, 6);
                out << " *= ";
                out.put(term, 6);
                out << ": ";
            } else {
                if (1==ino)     out << "    ";
                else            out << ", ";
                out << ino;
            }
            out.flush();
        }
        inline void done_iter(MEDDLY::output &out, double sec) const
        {
            if (verb < 4) return;
            out.put(sec, 12, 4);
            out << " sec";
            out.put(Fset->getCurrentNumNodes(), 12);
            out << " nodes";
            unsigned long mem = Fset->getCurrentMemoryUsed();
            unsigned units = 0;
            while (mem >= 1024) {
                mem /= 1024;
                ++units;
            }
            const char* uletters = " KMGTPEZYabcdefgh";
            out.put(mem, 5);
            out << ' ' << uletters[units] << "bytes\n";
            out.flush();
        }

        void accumulate(MEDDLY::output &out,
                std::vector <MEDDLY::dd_edge*> &A) const;
        void fold(MEDDLY::output &out,
                std::vector <MEDDLY::dd_edge*> &A) const;

    private:
        sorted_constraints constraints;    // model constraints

        MEDDLY::domain* D;      // domain for the forests
        MEDDLY::forest* Fset;   // boolean forest for constraints + solutions

    private:    // various command-line switches

        // should we reverse the constraint order
        bool reverse;

        // how to solve constraints
        char howsolve;
            // 'a': accumulate in depend order
            // 'd': dry run (don't solve at all)
            // 'f': fold (accumulate in pairs)

        // garbage collection
        char garbage;
            // 'm': mark and sweep
            // 'o': optimistic ref counts
            // 'p': pessimistic ref counts

        // number of solutions to display
        char displaysols;
            // '0': none
            // '1': pick one and show it
            // 'a': show all solutions

        // generic threshold; used for various solution algorithms
        unsigned thresh;

        // approximate cardinalities
        bool approx;

        // verbosity level
        int verb;

        // output file: the solutions (or null for none)
        const char* file_set;

};

#endif

