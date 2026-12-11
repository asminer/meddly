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

#ifndef RSGEN_MODEL_H
#define RSGEN_MODEL_H

#include "meddly/meddly.h"

/**
    Class for a "model" to help coordinate the various
    reachability set / distance function generation examples.
 */
class rsgen_model {
    public:
        struct level_axb {
                unsigned level;
                int scale;
                int delta;
            public:
                //
                // Updates the given level using
                //  x' = a * x + d
                //
                void set(unsigned lvl, int a, int d) {
                    MEDDLY_DCASSERT(lvl > 0);
                    level = lvl;
                    scale = a;
                    delta = d;
                }

                void swap(level_axb &x) {
                    unsigned k = level;
                    level = x.level;
                    x.level = k;
                    int t = scale;
                    scale = x.scale;
                    x.scale = t;
                    t = delta;
                    delta = x.delta;
                    x.delta = t;
                }

                inline bool before(const level_axb &x) {
                    return level < x.level;
                }
        };
    public:
        struct level_delta {
                unsigned level;
                int fr_val;
                int to_val;
            public:
                //
                // Updates the given level using
                // if (x == f) then x' == t
                //
                void set(unsigned lvl, int f, int t) {
                    MEDDLY_DCASSERT(lvl > 0);
                    MEDDLY_DCASSERT(f>=0);
                    MEDDLY_DCASSERT(t>=0);
                    level = lvl;
                    fr_val = f;
                    to_val = t;
                }

                void swap(level_delta &x) {
                    unsigned k = level;
                    level = x.level;
                    x.level = k;
                    int tmp = fr_val;
                    fr_val = x.fr_val;
                    x.fr_val = tmp;
                    tmp = to_val;
                    to_val = x.to_val;
                    x.to_val = tmp;
                }

                inline bool before(const level_delta &x) {
                    if (level < x.level) return true;
                    if (level > x.level) return false;
                    return fr_val < x.fr_val;
                }
        };
    public:
        class event {
                const char* name;
                int top_level;
            public:
                event(const char* name=nullptr);
                virtual ~event();

                inline const char* get_name() const { return name; }
                inline int get_top() const {
                    MEDDLY_DCASSERT(top_level > 0);
                    return top_level;
                }

                /**
                    Explicitly fire an event.
                        @param  curr    Current state
                        @param  next    Next state

                        @return true,   if the event can be fired in the
                                        current state
                                false,  otherwise
                */
                virtual bool fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &) = 0;

                /**
                    Build the next state function for this event.
                        @param  R       Edge to store the result
                        @return true,   iff we could build the relation.
                */
                virtual bool build_nsf(MEDDLY::dd_edge &R) = 0;

                // something for implicit relations here?

            protected:
                void set_top(int tl) {
                    MEDDLY_DCASSERT(tl > 0);
                    top_level = tl;
                }
        };
    public:
        class simple_event : public event {
                std::vector <level_axb> updates;
            public:
                /**
                    Create a "simple" event.
                        @param  name    Event name; used primarily
                                        for debugging.
                        @param  _upd    Updates, as a list of
                                        level_axb objects, with
                                        all of them applied independently
                                        at various levels.
                */
                simple_event(const char* name,
                        const std::vector <level_axb> &_upd);

                /**
                    Create a "simple" event.
                        @param  name    Event name; used primarily
                                        for debugging.
                        @param  pmstr   Update string. Element 0 is X.
                                        Element i tells how variable i
                                        is updated:
                                            '.' for no change
                                            '+' for add one
                                            '-' for subtract one.
                */
                simple_event(const char* name, const char* pmstr);

                virtual bool fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &next);

                virtual bool build_nsf(MEDDLY::dd_edge &R);

            protected:
                void show() const;
        };
    public:
        class kron_event : public event {
                std::vector <level_delta> updates;
            public:
                /**
                    Create a "Kronekcer" event.
                        @param  name    Event name; used primarily
                                        for debugging.
                        @param  _upd    Updates, as a list of level_delta
                                        objects, with all of them applied
                                        independently ("and"ed) at various
                                        levels. If there is more than one
                                        object at the same level, we "or"
                                        them.
                */
                kron_event(const char* name,
                        const std::vector <level_delta> &_upd);

                virtual bool fire(const MEDDLY::minterm &curr,
                        MEDDLY::minterm &next);

                virtual bool build_nsf(MEDDLY::dd_edge &R);

            protected:
                void show() const;
        };
    public:
        rsgen_model();
        virtual ~rsgen_model();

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
                build the events and call add_event() on each.

            @param  out     Stream to write to

            @return true on success, false on error
                    (assumed to be bad parameters, so
                    we will then display usage info).
        */
        virtual bool build_model(MEDDLY::output &out) = 0;

        /// Build the initial states, as a collection of minterms.
        virtual void build_initial(MEDDLY::minterm_coll &init) = 0;

        /**
            Generate.
            Will generate the state space or distance function,
            using the appropriate methods, as dictated by the
            command line switches.

                @param  out         Output stream
                @param  mxdstats    Show MXD stats?
                @param  mddstats    Show (EV+)MDD stats?
        */
        void generate(MEDDLY::output &out, bool mxdstats, bool mddstats);

        /// Build a monolithic relation.
        void build_monolithic(MEDDLY::dd_edge &R);

        /**
            Called automatically after generation.
            Default behavior is to simply show the cardinality.
        */
        virtual void after_generation(MEDDLY::output &out,
                const MEDDLY::dd_edge &e);

        /**
            Tear down the model.
            Allows us to then cal build_model() again after
            adjusting any model instance parameters.
            Children classes may override this, but should call
            the parent's method also.
        */
        virtual void destroy_model();

    protected:
        /// Options helper: section name
        void show_section(std::ostream &out, const char* secname) const;

        /// Options helper: synopsis
        void show_synopsis(std::ostream &out, const char* arg0,
                const char* usage) const;

        /// Options helper: show program description
        void show_description(std::ostream &out, const char* sec, const char* para) const;

        /// Options helper: show a switch and description
        /// (description lines are automatically split).
        /// switches should be 10 chars or fewer.
        ///     @param  out     Output stream
        ///     @param  sw      Switch name
        ///     @param  desc    Description
        ///     @param  def     If true, this is the default option.
        void show_switch(std::ostream &out, const char* sw, const char* desc,
                bool def=false) const;


        void gen_explicit(const MEDDLY::dd_edge &init, MEDDLY::dd_edge &RS);

        inline void set_domain(MEDDLY::domain* d) {
            MEDDLY_DCASSERT(d);
            MEDDLY_DCASSERT(!D);
            D = d;
        }

        inline MEDDLY::domain* get_domain() const {
            return D;
        }

        inline void add_event(event* e) {
            if (e) events.push_back(e);
        }

        inline const std::vector <event*> & get_events() const {
            return events;
        }

        /**
            Get the theoretical number of reachable states.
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

        inline static const char* basename(const char* path) {
            const char* b = path;
            for (; *path; path++) {
                if ('/' == *path) b = path+1;
            }
            return b;
        }
        inline static const char* copy_next_word(const char* line,
                char* w, unsigned maxw)
        {
            maxw--;
            unsigned i = 0;
            bool leading = true;
            for (;; ++line) {
                if (*line == 0) {
                    w[i] = 0;
                    break;
                }
                if (' ' == *line) {
                    if (leading) continue;
                    w[i] = 0;
                    break;
                }
                leading = false;
                w[i] = *line;
                i++;
                if (i >= maxw) {
                    w[i] = 0;
                    break;
                }
            }
            return w[0] ? line : nullptr;
        }

        static void printStats(MEDDLY::output &out, const MEDDLY::forest* F);

        //
        // Set / get various options
        //

        inline void set_set_type(char t) {
            set_type = t;
        }
        inline char get_set_type() const {
            return set_type;
        }
        inline const char* get_set_name() const {
            return ('b' != set_type)
                ? "distance function"
                : "reachability set";
        }
        inline const char* get_Set_name() const {
            return ('b' != set_type)
                ? "Distance function"
                : "Reachability set";
        }
        inline bool is_forward() const {
            return forwd;
        }
        inline void set_forward(bool f) {
            forwd = f;
        }
        inline const char* get_direction() const {
            return forwd ? "forward" : "backward";
        }

        inline void set_gen_method(char g) {
            gen_method = g;
            if ('x' == g) {
                reltype = ' ';
            } else {
                reltype = 'm';
            }
        }
        inline char get_gen_method() const {
            return gen_method;
        }

        inline void set_garbage(char g) {
            garbage = g;
        }
        inline char get_garbage() const {
            return garbage;
        }

        void write_to_file(const char* what, const MEDDLY::dd_edge &who,
                const char* outfile);

        void trad_with_checkpoints(const MEDDLY::dd_edge &relation,
                const MEDDLY::dd_edge &initial, MEDDLY::dd_edge &reachable);

        inline void default_approx() {
            approx = true;
        }
        inline void default_exact() {
            approx = false;
        }
        inline bool approx_cardinality() const {
            return approx;
        }

        //
        // Enable / disable command-line switches for options
        //
        inline void disable_generation_types() {
            allow_generation_types = false;
        }
        inline void disable_output_options() {
            allow_output_files = false;
        }

        /**
            Generate an "oracle" file of minterms from an edge.
         */
        void write_oracle(MEDDLY::output &out, const MEDDLY::dd_edge &e) const;

        /**
            Read in all minterms from an "oracle", into a minterm collection.
        */
        void read_oracle(MEDDLY::input &inf, MEDDLY::minterm_coll &mtc) const;

        /**
            Read in selected minterms from an "oracle",
            into a minterm collection.
                @param  inf     File to read from
                @param  mtc     Collection to read into
                @param  val     Value to match
        */
        void read_oracle(MEDDLY::input &inf, MEDDLY::minterm_coll &mtc,
                MEDDLY::rangeval val) const;

        /**
            Verify reachset / distance function edge
                @param  out     Output stream for progress / feedback
                @param  inf     File stream for the oracle
                @param  e       Edge to check
         */
        void verify_oracle(MEDDLY::output &out, std::istream &inf,
                const MEDDLY::dd_edge &e);

        /**
            Verify a set against a collection of minterms.
            Throws "mismatch" on mismatch.
                @param  out     Output stream for progress / feedback
                @param  mtc     Collection of minterms to compare against
                @param  e       Edge encoding a set
        */
        void verify_set(MEDDLY::output &out, const MEDDLY::minterm_coll &mtc,
                const MEDDLY::dd_edge &e) const;

        /**
            Override in derived classes, to add header information
            to an oracle.
        */
        virtual void write_oracle_header(MEDDLY::output &out) const;

        /**
            Override in derived classes, to read header information
            from an oracle (and then probably verify it?)
        */
        virtual void read_oracle_header(MEDDLY::input &inf) const;

    private:
        const char* chkpt_path(unsigned iter) const;
        void write_checkpoint(unsigned iter, const MEDDLY::dd_edge &e) const;
        void read_checkpoint(unsigned iter, MEDDLY::dd_edge &e) const;
        void validate_checkpoint(unsigned iter, const MEDDLY::dd_edge &e) const;

    private:
        std::vector <event*> events;    // model events

        MEDDLY::domain* D;      // domain for the forests

        MEDDLY::forest* Fset;   // forest for reachset or distances
        MEDDLY::forest* Fmxd;   // forest for relation, or null

        unsigned expl_batch;    // batch size for explicit

        // What are we building?
        char set_type;
            // '+': distances using ev+
            // 'i': distances using mt integer
            // 'b': reachable states using mt boolean

        // generation method
        char gen_method;
            // 'x': explicit
            // 'f': traditional with frontier
            // 't': traditional without frontier
            // 'd': default saturation
            // '1': saturation v1
            // '2': saturation v2
            // '3': saturation v3

        // relation type
        char reltype;
            // ' ': none (for explicit)
            // 'm': monolithic

        // garbage collection
        char garbage;
            // 'm': mark and sweep
            // 'o': optimistic ref counts
            // 'p': pessimistic ref counts

        // forward generation?
        bool forwd;

        // approximate cardinalities
        bool approx;

        // verbosity level
        int verb;

        // output file: the relation (or null for none)
        const char* file_rel;

        // output file: the reachability set (or null for none)
        const char* file_set;

        // checkpoint directory
        const char* check_dir;

        // ==========================================================

        // are generation type options enabled?
        bool allow_generation_types;

        // are output file options enabled?
        bool allow_output_files;

};

#endif
