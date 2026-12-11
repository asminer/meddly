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

#ifndef SATUR_SETS_V3_H
#define SATUR_SETS_V3_H

#include "../defines.h"
#include "satur_index.h"

#include "../forest.h"
#include "../oper_unary.h"
#include "../oper_binary.h"
#include "../ops_builtin.h"
#include "../ct_vector.h"
#include "../forest_levels.h"
#include "../forest_edgerules.h"

#include "prepost_common.h"
#include "../operators.h"

// ************************************************************************
// ************************************************************************

/*
    Template class for saturation (version 3) operations,
    when the relation is MT-based.

    Template parameters:

        EOP: one of the EdgeOp classes in forests_edgerules.h.

        ATYPE: arithmetic type class, must provide the following methods.

            /// Get the operation name, for display purposes
            static const char* name(bool forwd);

            /// Return true if the given edge is unreachable
            static bool isUnreachable(const edge_value &cv, node_handle c);

            /// Set an edge to be unreachable
            static void setUnreachable(edge_value &cv, node_handle &c);

            /// Set all edges of an unpacked node to unreachable
            static void setAllUnreachable(unpacked_node *u);

            /// Get the accumulate operation for result nodes.
            static binary_operation* accumulateOp(const forest* resF);

            /// Apply the operation when b is a terminal node.
            static void apply(
                const forest* fa, const edge_value &av, node_handle a,
                const forest* fb, node_handle b,
                const forest* fc, edge_value &cv, node_handle &c
            );

*/
namespace MEDDLY {

    template <class EOP, class ATYPE>
    class saturation3_set_mtrel : public binary_operation {
        public:
            saturation3_set_mtrel(bool fwd,
                    forest* arg1, forest* arg2, forest* res);

            virtual ~saturation3_set_mtrel();

            virtual void compute(int L, unsigned in,
                    const edge_value &av, node_handle ap,
                    const edge_value &bv, node_handle bp,
                    edge_value &cv, node_handle &cp);

        protected:

            /*
                For an input set (av, A) in resF,
                saturate it with respect to relation R,
                and return the result in (cv, C).
             */
            void saturate(int L, const edge_value &av, node_handle A,
                    node_handle R, edge_value &cv, node_handle &C);


            /* For an input set (av, A) in resF,
             * determine saturated node (cv, C) in resF,
             * with respect to relation R.
             * will saturate children.
             */
            /*
            void satbelow(int L, const edge_value &av, node_handle A, node_handle R,
                    edge_value &cv, node_handle &C);
            */

            /*
             * core of saturate. will NOT saturate children.
             */
            /*
            inline void saturate(unpacked_node *C, node_handle R)
            {
                MEDDLY_DCASSERT(C);
                if (R) {
                    _saturate(C, R);
                }
            }
            */

            // void _saturate(unpacked_node *C, node_handle R);

            inline const char* opName() {
                return FORWD ? "fwd-sat3" : "bck-sat3";
            }

        private:
            void initSplit();
            void fillSplit(int L, node_handle top);

            inline const edge_value &edgeval(unpacked_node *U, unsigned i) const
            {
                if (EOP::hasEdgeValues()) {
                    return U->edgeval(i);
                } else {
                    return nothing;
                }
            }

            //
            // Correctly do C[i] = C[i] + <v, p>
            // Return true iff C[i] was updated
            //
            inline bool addToCi(int nextL, unpacked_node *C, unsigned i,
                    const edge_value &v, node_handle p)
            {
                if (ATYPE::isUnreachable(v, p)) return false;
                if (ATYPE::isUnreachable(edgeval(C, i), C->down(i)))
                {
                    C->setFull(i, v, p);
                    return true;
                }
                edge_value  newdv;
                node_handle newdp;
                accumulateOp->compute(nextL, ~0,
                    edgeval(C, i), C->down(i), v, p, newdv, newdp
                );
                resF->unlinkNode(p);
                bool changed;
                if (EOP::hasEdgeValues()) {
                    changed = (newdp != C->down(i)) || (newdv != edgeval(C,i));
                } else {
                    changed = (newdp != C->down(i));
                }
                resF->unlinkNode(C->down(i));
                C->setFull(i, newdv, newdp);
                return changed;
            }

        private:
            /// Helper for exploring indexes, by level.
            /// TBD: make this a template
            std::vector <satur_index_basic> explorers;

            ct_entry_type* sat_ct;
            unary_operation*  copyOp;
            binary_operation* fireOp;   // use ordinary post-image!
            binary_operation* accumulateOp;
            const bool FORWD;
#ifdef TRACE
            ostream_output out;
            unsigned top_count;
#endif

            edge_value nothing;

            // should we store levels in the cache
            bool store_levels;

#ifdef COUNT_CALLS
            size_t sat_calls;
            size_t recfire_calls;
#endif

    }; // class
}; // namespace MEDDLY

// ************************************************************************
// constructor
// ************************************************************************

template <class EOP, class ATYPE>
MEDDLY::saturation3_set_mtrel<EOP, ATYPE>
    ::saturation3_set_mtrel(bool fwd, forest* arg1, forest* arg2, forest* res)
    : binary_operation(arg1, arg2, res), FORWD(fwd)
#ifdef TRACE
      , out(std::cout), top_count(0)
#endif
{
    checkDomains(__FILE__, __LINE__);
    checkRelations(__FILE__, __LINE__, SET, RELATION, SET);
    checkLabelings(__FILE__, __LINE__,
        res->getEdgeLabeling(),
        edge_labeling::MULTI_TERMINAL,
        res->getEdgeLabeling()
    );

    if (arg1F->getRangeType() != resF->getRangeType()) {
        throw error(error::TYPE_MISMATCH, __FILE__, __LINE__);
    }

    //
    // Helper operations
    //
    copyOp = build(COPY, arg1F, resF);
    MEDDLY_DCASSERT(copyOp);

    accumulateOp = ATYPE::accumulateOp(res);
    MEDDLY_DCASSERT(accumulateOp);

    fireOp = fwd    ? build(POST_IMAGE, arg1, arg2, res)
                    : build(PRE_IMAGE, arg1, arg2, res);
    MEDDLY_DCASSERT(fireOp);

    //
    // Build keys and results for the compute tables.
    // If the set is fully-reduced, then we need to store the level in the CT.
    //
    store_levels = resF->isFullyReduced();

    sat_ct  = new ct_entry_type("saturate");

    if (store_levels) {
        sat_ct->setFixed('I', resF, arg2F);
    } else {
        sat_ct->setFixed(resF, arg2F);
    }

    if (EOP::hasEdgeValues()) {
        sat_ct->setResult(EOP::edgeValueTypeLetter(), resF);
    } else {
        sat_ct->setResult(resF);
    }

    sat_ct->doneBuilding();

    //
    // Initialize explorers
    //
    explorers.resize(arg2F->getNumVariables()+1);
    for (unsigned i=1; i<explorers.size(); i++) {
        explorers[i].attach(arg2F, i, FORWD);
    }
}

// ************************************************************************
// destructor
// ************************************************************************

template <class EOP, class ATYPE>
MEDDLY::saturation3_set_mtrel<EOP, ATYPE>::~saturation3_set_mtrel()
{
    sat_ct->markForDestroy();
}

// ************************************************************************
//
// compute()
//
// ************************************************************************

template <class EOP, class ATYPE>
void MEDDLY::saturation3_set_mtrel<EOP, ATYPE>
    ::compute(int L, unsigned,
        const edge_value &av, node_handle ap,
        const edge_value &bv, node_handle bp,
        edge_value &cv, node_handle &cp)
{
    MEDDLY_DCASSERT(bv.isVoid());
    IGNORE_UNUSED(bv);

#ifdef TRACE
    out.indentation(0);
    ++top_count;
    out << opName() << " #" << top_count << " begin\n";

    out << "Relation:\n";
    dd_edge B(arg2F);
    B.set(bv, arg2F->linkNode(bp));
    B.showGraph(out);
#endif
#ifdef COUNT_CALLS
    sat_calls = 0;
    recfire_calls = 0;
#endif

    //
    // Copy (av, ap) from arg1F to resF, then operate entirely in resF
    //
    edge_value acv;
    node_handle acp;
    copyOp->compute(L, ~0, av, ap, acv, acp);

    //
    // Saturate
    //
    saturate(L, acv, acp, bp, cv, cp);
    resF->unlinkNode(acp);

#ifdef TRACE
    out << opName() << " #" << top_count << " end\n";
#endif
#ifdef COUNT_CALLS
    std::cout << "#saturate calls: " << sat_calls << "\n";
    std::cout << "#recfire  calls: " << recfire_calls << "\n";
#endif
}

// ************************************************************************
//
// saturate
//
// ************************************************************************

template <class EOP, class ATYPE>
void MEDDLY::saturation3_set_mtrel<EOP, ATYPE>::saturate(int L,
        const edge_value &av, node_handle A, node_handle R,
        edge_value &cv, node_handle &C)
{
    MEDDLY_DCASSERT(L>0);

    // **************************************************************
    //
    // Check terminal cases
    //
    // **************************************************************
    if ( (0==R) || ATYPE::isUnreachable(cv, C) ) {
        cv = av;
        C = resF->linkNode(A);
        return;
    }

#ifdef TRACE
    out << ATYPE::name(FORWD) << " saturate_3(" << L << ", ";
    resF->showEdge(out, av, A);
    out << ", " << R << ")\n";
#endif

    // **************************************************************
    //
    // Check the compute table
    //
    // **************************************************************
    ct_vector key(sat_ct->getKeySize());
    ct_vector res(sat_ct->getResultSize());
    if (store_levels) {
        key[0].setI(L);
        key[1].setN(A);
        key[2].setN(R);
    } else {
        key[0].setN(A);
        key[1].setN(R);
    }

    if (sat_ct->findCT(key, res)) {
        //
        // compute table hit
        //
        if (EOP::hasEdgeValues()) {
            res[0].get(cv);
            EOP::accumulateOp(cv, av);
            C = resF->linkNode(res[1].getN());
            EOP::normalize(cv, C);
        } else {
            EOP::clear(cv);
            C = resF->linkNode(res[0].getN());
        }
#ifdef TRACE
        out << "CT hit ";
        key.show(out);
        out << " -> ";
        res.show(out);
        out << "\n";
#endif
        return;
        //
        // done compute table hit
        //
    }

    // **************************************************************
    //
    // Compute table 'miss'; do computation
    //
    // **************************************************************
#ifdef COUNT_CALLS
    ++sat_calls;
#endif

    //
    // Initialize node A reader
    //
    unpacked_node* Au = unpacked_node::New(resF, SPARSE_ONLY);
    const int Alevel = resF->getNodeLevel(A);
    if (Alevel < L) {
        edge_value zero;
        EOP::clear(zero);
        Au->initRedundant(L, zero, A);
    } else {
        Au->initFromNode(A);
    }

#ifdef TRACE
    out << "saturating node: ";
    Au->show(out, true);
    out.indent_more();
    out << "\n";
#endif

    //
    // Initialize explorer
    //
    unsigned i, j;
    node_handle d;
    explorers[L].restart(R);

    //
    // Copy A into C, updating ref counts, and
    // initializing the explore queue.
    //
    unpacked_node* Cu = unpacked_node::newWritable(resF, L, FULL_ONLY);
    ATYPE::setAllUnreachable(Cu);
    for (unsigned z=0; z<Au->getSize(); z++) {
        const unsigned i = Au->index(z);
        edge_value cdv = edgeval(Au, z);
        node_handle cdp = Au->down(z);
        if (!ATYPE::isUnreachable(cdv, cdp)) {
            explorers[L].wasUpdated(i);
            Cu->setFull(i, cdv, resF->linkNode(cdp));
        }
    }
#ifdef TRACE
    out.indent_more();
    out << "Level " << L << " explorer:\n";
    explorers[L].show(out);
    out.indent_less();
    out.put('\n');
#endif
    unpacked_node::Recycle(Au);
#ifdef DEVELOPMENT_CODE
    Au = nullptr;
#endif

    //
    // Saturation loop :)
    //
    while (explorers[L].nextEdge(i, j, d)) {
        edge_value nev;
        node_handle ndp;

#ifdef TRACE
        out << "exploring " << i << "->" << j << " down " << d << "\n";
#endif
        if (i == j) {
            saturate(L-1, edgeval(Cu, i), Cu->down(i), d, nev, ndp);
            resF->unlinkNode(Cu->down(i));
            Cu->setFull(i, nev, ndp);
            continue;
        }

        if (ATYPE::areAllReachable(edgeval(Cu, j), Cu->down(j))) {
#ifdef TRACE
            out << "    target index all reachable; skipping\n";
#endif
            continue;
        }
        explorers[L].confirm(j);

#ifdef COUNT_CALLS
        ++recfire_calls;
#endif
        fireOp->compute(L-1, ~0, edgeval(Cu, i), Cu->down(i), nothing, d,
                nev, ndp);

        if (addToCi(L-1, Cu, j, nev, ndp)) {
#ifdef TRACE
            out << "element " << j << " was updated\n";
#endif
            explorers[L].wasUpdated(j);
        }
#ifdef TRACE
        out << "after firing " << i << "->" << j << " down " << d
            << " node C is ";
        Cu->show(out, false);
        out.put('\n');
#endif
    }


#ifdef TRACE
    out.indent_less();
    out.put('\n');
    out << "done saturating node C: ";
    Cu->show(out, true);
    out << "\n";
#endif

    //
    // Reduce
    //
    resF->createReducedNode(Cu, cv, C);
#ifdef TRACE
    out << "reduced to ";
    resF->showEdge(out, cv, C);
    out << ": ";
    resF->showNode(out, C, SHOW_DETAILS);
    out << "\n";
#endif

    //
    // Save result in CT
    //
    if (EOP::hasEdgeValues()) {
        res[0].set(cv);
        res[1].setN(C);
    } else {
        res[0].setN(C);
    }
    sat_ct->addCT(key, res);

    //
    // Adjust result
    //
    EOP::accumulateOp(cv, av);
    EOP::normalize(cv, C);
}


// ************************************************************************
//
// satbelow
//
// ************************************************************************

#if 0

template <class EOP, class ATYPE>
void MEDDLY::saturation3_set_mtrel<EOP, ATYPE>::satbelow(int L,
        const edge_value &av, node_handle A, node_handle R,
        edge_value &cv, node_handle &C)
{
    // **************************************************************
    //
    // Check terminal cases
    //
    // **************************************************************
    if (ATYPE::isUnreachable(av, A)) {
        ATYPE::setUnreachable(cv, C);
        C = resF->makeRedundantsTo(C, 0, L);
        return;
    }
    if (0==R) {
        cv = av;
        C = resF->linkNode(A);
        return;
    }

#ifdef COUNT_CALLS
    ++sat_calls;
#endif

#ifdef TRACE
    out << ATYPE::name(FORWD) << " saturate_3(" << L << ", ";
    resF->showEdge(out, av, A);
    out << ", " << R << ")\n";
#endif

    // **************************************************************
    //
    // Check the compute table
    //
    // **************************************************************
    ct_vector key(sat_ct->getKeySize());
    ct_vector res(sat_ct->getResultSize());
    if (store_levels) {
        key[0].setI(L);
        key[1].setN(A);
        key[2].setN(R);
    } else {
        key[0].setN(A);
        key[1].setN(R);
    }

    if (sat_ct->findCT(key, res)) {
        //
        // compute table hit
        //
        if (EOP::hasEdgeValues()) {
            res[0].get(cv);
            EOP::accumulateOp(cv, av);
            C = resF->linkNode(res[1].getN());
            EOP::normalize(cv, C);
        } else {
            EOP::clear(cv);
            C = resF->linkNode(res[0].getN());
        }
#ifdef TRACE
        out << "CT hit ";
        key.show(out);
        out << " -> ";
        res.show(out);
        out << "\n";
#endif
        return;
        //
        // done compute table hit
        //
    }

    // **************************************************************
    //
    // Compute table 'miss'; do computation
    //
    // **************************************************************

    //
    // We'll need this eventually anyway, so let's use it
    // here for getting diagonals of R.
    //
    explorers[L].restart(R);
#ifdef TRACE
    out.indent_more();
    out << "Level " << L << " explorer:\n";
    explorers[L].show(out);
    out.indent_less();
    out.put('\n');
#endif

    //
    // Copy A to C, saturating children as we go
    //
    unpacked_node* Au = unpacked_node::New(resF, SPARSE_ONLY);
    const int Alevel = resF->getNodeLevel(A);
    if (Alevel < L) {
        edge_value zero;
        EOP::clear(zero);
        Au->initRedundant(L, zero, A);
    } else {
        Au->initFromNode(A);
    }

    unpacked_node* Cu = unpacked_node::newWritable(resF, L, FULL_ONLY);
    ATYPE::setAllUnreachable(Cu);
    bool Cempty = true;

#ifdef TRACE
    out << "saturating children, node A: ";
    Au->show(out, true);
    out << "\n";
#endif

    for (unsigned z = 0; z<Au->getSize(); z++) {
        node_handle cdp;
        edge_value cdv;
        const unsigned i = Au->index(z);
        explorers[L].confirm(i);
        satbelow(L-1, edgeval(Au, z), Au->down(z),
                explorers[L].getDiagonal(i), cdv, cdp);

        if (!ATYPE::isUnreachable(cdv, cdp)) {
            Cu->setFull(i, cdv, cdp);
            Cempty = false;
        }
    }

    unpacked_node::Recycle(Au);
#ifdef DEVELOPMENT_CODE
    Au = nullptr;
#endif

#ifdef TRACE
    out << "done saturating children, node C: ";
    Cu->show(out, true);
    out.put('\n');
#endif

    if (!Cempty && R) {

#ifdef TRACE
        out << "saturating this node";
        out.indent_more();
        out.put('\n');
#endif

        saturate(Cu, R);

#ifdef TRACE
        out.indent_less();
        out.put('\n');
        out << "done saturating node C: ";
        Cu->show(out, true);
        out << "\n";
#endif
    }

    //
    // Reduce
    //
    resF->createReducedNode(Cu, cv, C);
#ifdef TRACE
    out << "reduced to ";
    resF->showEdge(out, cv, C);
    out << ": ";
    resF->showNode(out, C, SHOW_DETAILS);
    out << "\n";
#endif

    //
    // Save result in CT
    //
    if (EOP::hasEdgeValues()) {
        res[0].set(cv);
        res[1].setN(C);
    } else {
        res[0].setN(C);
    }
    sat_ct->addCT(key, res);

    //
    // Adjust result
    //
    EOP::accumulateOp(cv, av);
    EOP::normalize(cv, C);
}

// ************************************************************************
//
// _saturate()
//
// ************************************************************************
template <class EOP, class ATYPE>
void MEDDLY::saturation3_set_mtrel<EOP, ATYPE>::
    _saturate(unpacked_node *Cu, node_handle R)
{
    MEDDLY_DCASSERT(R);

    //
    // Initialize explorer
    //
    const int L = Cu->getLevel();
    unsigned i, j;
    node_handle d;
    explorers[L].restart(R);
    for (i=0; i<Cu->getSize(); i++) {
        if (Cu->down(i)) {
            explorers[L].wasUpdated(i);
        }
    }
#ifdef TRACE
    explorers[L].show(out);
#endif
    //
    // Saturation loop :)
    //
    while (explorers[L].nextEdge(i, j, d)) {
        if (i == j) {
            // TBD: saturate here
            continue;
        }

#ifdef TRACE
        out << "firing " << i << "->" << j << " down " << d << "\n";
#endif
        if (ATYPE::areAllReachable(edgeval(Cu, j), Cu->down(j))) {
#ifdef TRACE
            out << "    target index all reachable; skipping\n";
#endif
            continue;
        }
        node_handle rfp;
        edge_value  rfv;
        explorers[L].confirm(j);

        fireOp->compute(L-1, ~0, edgeval(Cu, i), Cu->down(i), nothing, d,
                rfv, rfp);

        if (addToCi(L-1, Cu, j, rfv, rfp)) {
#ifdef TRACE
            out << "element " << j << " was updated\n";
#endif
            explorers[L].wasUpdated(j);
        }
#ifdef TRACE
        out << "after firing " << i << "->" << j << " down " << d
            << " node C is ";
        Cu->show(out, false);
        out.put('\n');
#endif
    }

}

#endif // if 0

#endif // include guard
