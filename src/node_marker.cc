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

#include "meddly/forest.h"
#include "meddly/forest_levels.h"
#include "meddly/node_marker.h"
#include "meddly/operators.h"

// #define DEBUG_MARK

// ******************************************************************
// *                                                                *
// *                 node_marker::io_style  methods                 *
// *                                                                *
// ******************************************************************

MEDDLY::node_marker::io_style::
    io_style(const forest* F, node_storage_flags fs)
    :   level_width(digits(F->getNumVariables())),
        node_width(digits(F->getCurrentNumNodes()))
{
    For = F;
    U = unpacked_node::New(F, fs);
}

MEDDLY::node_marker::io_style::~io_style()
{
    unpacked_node::Recycle(U);
}

void MEDDLY::node_marker::io_style::write_begin_level(output &s, int k)
{
    //
    // Show level name
    //
    s << "Level: ";
    s.put(k, level_width);
    s << " Var: ";
    const variable* v = For->getDomain()->getVar(
            unsigned(For->getVarByLevel(ABS(k)))
    );
    char primed = (k>0) ? ' ' : '\'';
    if (v->hasName()) {
        s << v->getName() << primed << '\n';
    } else {
        s << For->getVarByLevel(ABS(k)) << primed << '\n';
    }
}

void MEDDLY::node_marker::io_style::write_node(output &s, node_handle p)
{
    //
    // Show the node
    //
    s << "    node:";
    s.put(p, node_width);
    if (For->usesReferenceCounts()) {
        s << " incount: ";
        s.put(For->getNodeInCount(p));
    }
    s.put(' ');
    U->initFromNode(p);
    U->show(s, true);
    s.put('\n');
}

void MEDDLY::node_marker::io_style::write_end_level(output &, int)
{
    // s << "\n";
}

void MEDDLY::node_marker::io_style::verify_begin_level(input &, int)
{
    // default is do nothing
}

void MEDDLY::node_marker::io_style::verify_node(input &, node_handle)
{
    // default is do nothing
}

void MEDDLY::node_marker::io_style::verify_end_level(input &, int)
{
    // default is do nothing
}


// ******************************************************************
// *                                                                *
// *                      node_marker  methods                      *
// *                                                                *
// ******************************************************************

MEDDLY::node_marker::node_marker(forest* F, array_watcher* w)
    : marked(w)
{
    S_top = nullptr;
    S_free = nullptr;

    For = F;
    if (For) {
        marked.expand(size_t(For->getLastNode() + 2));
    }
    marked.clearAll();
}


MEDDLY::node_marker::~node_marker()
{
    while (S_top) {
        mystack* n = S_top->next;
        delete S_top;
        S_top = n;
    }
    while (S_free) {
        mystack* n = S_free->next;
        delete S_free;
        S_free = n;
    }
}

//
// Public methods
//

size_t MEDDLY::node_marker::countEdges() const
{
    MEDDLY_DCASSERT(For);

    size_t ec = 0;
    unpacked_node* M = unpacked_node::New(For, FULL_ONLY);
    size_t i=0;
    while( (i=marked.firstOne(i+1)) < marked.getSize() )
    {
        M->initFromNode(i);
        // For->unpackNode(M, i, FULL_ONLY);
        ec += M->getSize();
    }
    unpacked_node::Recycle(M);
    return ec;
}

size_t MEDDLY::node_marker::countNonzeroEdges() const
{
    MEDDLY_DCASSERT(For);

    size_t ec = 0;
    unpacked_node* M = unpacked_node::New(For, SPARSE_ONLY);
    size_t i=0;
    while( (i=marked.firstOne(i+1)) < marked.getSize() )
    {
        M->initFromNode(i);
        // For->unpackNode(M, i, SPARSE_ONLY);
        ec += M->getSize();
    }
    unpacked_node::Recycle(M);
    return ec;
}

void MEDDLY::node_marker::showByLevelsTopDown(output &s, io_style *st)
    const
{
    const bool use_default = !st;
    if (use_default) {
        MEDDLY_DCASSERT(nullptr == st);
        st = new io_style(getParent(), FULL_OR_SPARSE);
    }

    //
    // visit levels from top down
    //
    for (int k=int(For->getNumVariables()); k; k = MXD_levels::downLevel(k)) {
        if (k<0 && !For->isForRelations()) continue;
        size_t p=0;
        st->write_begin_level(s, k);
        while( (p=marked.firstOne(p+1)) < marked.getSize() )
        {
            if (For->getNodeLevel(p) != k) continue;
            st->write_node(s, p);
        } // for p
        st->write_end_level(s, k);
    } // for k

    // cleanup
    if (use_default) {
        delete st;
    }
}

void MEDDLY::node_marker::showByLevelsBottomUp(output &s, io_style *st)
    const
{
    const bool use_default = !st;
    if (use_default) {
        MEDDLY_DCASSERT(nullptr == st);
        st = new io_style(getParent(), FULL_OR_SPARSE);
    }

    //
    // visit levels from top down
    //
    for (int k=-1;
            unsigned(ABS(k)) <= For->getNumVariables();
            k = MXD_levels::upLevel(k))
    {
        if (k<0 && !For->isForRelations()) continue;
        size_t p=0;
        st->write_begin_level(s, k);
        while( (p=marked.firstOne(p+1)) < marked.getSize() )
        {
            if (For->getNodeLevel(p) != k) continue;
            st->write_node(s, p);
        } // for p
        st->write_end_level(s, k);
    } // for k

    // cleanup
    if (use_default) {
        delete st;
    }
}

void MEDDLY::node_marker::verifyByLevelsBottomUp(input &s, io_style *st)
    const
{
    const bool use_default = !st;
    if (use_default) {
        MEDDLY_DCASSERT(nullptr == st);
        st = new io_style(getParent(), FULL_OR_SPARSE);
    }

    //
    // visit levels from top down
    //
    for (int k=-1;
            unsigned(ABS(k)) <= For->getNumVariables();
            k = MXD_levels::upLevel(k))
    {
        if (k<0 && !For->isForRelations()) continue;
        size_t p=0;
        st->verify_begin_level(s, k);
        while( (p=marked.firstOne(p+1)) < marked.getSize() )
        {
            if (For->getNodeLevel(p) != k) continue;
            st->verify_node(s, p);
        } // for p
        st->verify_end_level(s, k);
    } // for k

    // cleanup
    if (use_default) {
        delete st;
    }
}


void MEDDLY::node_marker::showAsMatrixTopDown(output &s) const
{
    if (!For->isForRelations()) {
        throw error(error::TYPE_MISMATCH, __FILE__, __LINE__);
    }

    MEDDLY_DCASSERT(For);

    const int lwid = (int) digits(For->getNumVariables());

    for (int k=int(For->getNumVariables()); k; --k) {
        s.indent_more();
        s << "Level: ";
        s.put(k, lwid);
        s << " Var: ";
        const variable* v = For->getDomain()->getVar(
            unsigned(For->getVarByLevel(k))
        );
        if (v->hasName()) {
            s << v->getName() << '\n';
        } else {
            s << For->getVarByLevel(ABS(k)) << '\n';
        }

        size_t i=0;
        while( (i=marked.firstOne(i+1)) < marked.getSize() )
        {
            if (For->getNodeLevel(i) != k) continue;
            //
            // Show the node
            //
            rel_node* RN = For->buildRelNode(i);
            s << "Node " << i << ": ";
            RN->show(s);
            For->doneRelNode(RN);
        } // for i

        s.indent_less();
        s.put('\n');

    } // for k
}

void MEDDLY::node_marker::getNodesAtLevel(int k, std::vector <node_handle> &v)
    const
{
    MEDDLY_DCASSERT(For);

    size_t i=0;
    while( (i=marked.firstOne(i+1)) < marked.getSize() )
    {
        if (For->getNodeLevel(i) != k) continue;
        v.push_back(i);
    } // for i
}

void MEDDLY::node_marker::getTerminals(std::set <node_handle> &v) const
{
    MEDDLY_DCASSERT(For);

    unpacked_node* M = unpacked_node::New(For, SPARSE_ONLY);

    size_t i=0;
    while( (i=marked.firstOne(i+1)) < marked.getSize() )
    {
        M->initFromNode(i);
        // For->unpackNode(M, i, SPARSE_ONLY);
        for (unsigned j=0; j<M->getSize(); j++) {
            if (M->down(j)>0) continue;
            // M->down(j) is a terminal node handle
            v.insert(M->down(j));
        }
    }

    unpacked_node::Recycle(M);
}

//
// Private methods
//

void MEDDLY::node_marker::_mark(node_handle p)
{
    MEDDLY_DCASSERT(For);

    MEDDLY_CHECK_RANGE(1, p, long(marked.getSize()));
    const node_storage* nodeMan = For->getNodeManager();
    MEDDLY_DCASSERT(nodeMan);

    MEDDLY_DCASSERT(!S_top);

    push();
    addToQueue(p);

    while (S_top) {
#ifdef DEBUG_MARK
        debug(S_top);
#endif
        if (S_top->queue.empty()) {
#ifdef DEBUG_MARK
            std::cerr << "\tempty; popping\n";
#endif
            pop();
            continue;
        }

        p = S_top->queue.back();
        S_top->queue.pop_back();
#ifdef DEBUG_MARK
        std::cerr << "\texploring " << p << "\n";
#endif
        MEDDLY_CHECK_RANGE(1, p, long(marked.getSize()));

        //
        // If S_top is empty, we can re-use it; otherwise
        // we need to push an empty queue onto the stack.
        //
        if (!S_top->queue.empty()) {
            push();
        }
        nodeMan->addDownToQueue( *this, For->getNodeAddress(p) );
    }

}

void MEDDLY::node_marker::debug(const mystack *s)
{
    std::cerr << "Exploring " << s << ": {";
    for (size_t i=0; i<s->queue.size(); i++) {
        if (i) std::cerr << ", ";
        std::cerr << s->queue[i];
    }
    std::cerr << "}\n";
}

