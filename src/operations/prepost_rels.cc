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

#include "meddly/defines.h"
#include "meddly/operations/prepost_rels.h"

#include "meddly/ops_builtin.h"
#include "meddly/ct_vector.h"
#include "meddly/oper_unary.h"
#include "meddly/oper_binary.h"

#include "meddly/ct_entry_key.h"
#include "meddly/ct_entry_result.h"
#include "meddly/compute_table.h"
#include "meddly/forest_levels.h"
#include "meddly/forest_edgerules.h"

// #define TRACE_ALL_OPS
// #define TRACE

#ifdef TRACE
#include "meddly/operators.h"
#endif

// ******************************************************************
// *                                                                *
// *                           Front  end                           *
// *                                                                *
// ******************************************************************

