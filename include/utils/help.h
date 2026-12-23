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

#ifndef HELP_H
#define HELP_H

#include "meddly/io.h"

/*
    Some handy routines for online help,
    namely to display command line switches and such.
*/

namespace HELP {

    /**
        Show the synopsis of how to run the executable.
            @param  out     Output stream
            @param  arg0    Executable from command line
            @param  usage   Usage information
     */
    void show_synopsis(std::ostream &out, const char* arg0, const char* usage);

    /**
        Show a section name.
            @param  out     Output stream
            @param  secname The section name
     */
    void show_section(std::ostream &out, const char* secname);

    /**
        Show program description.
        A long-ish paragraph describing what the program does.
            @param  out     Output stream
            @param  sec     Section name before the description
            @param  par     Paragraph description. Lines automatically split.
    */
    void show_description(std::ostream &out, const char* sec, const char* par);

    /**
        Show a switch and description
        (description lines are automatically split).
        switches should be 10 chars or fewer.
            @param  out     Output stream
            @param  sw      Switch name
            @param  desc    Description
            @param  def     If true, this is the default option.
    */
    void show_switch(std::ostream &out, const char* sw, const char* desc,
                bool def=false);

    /**
        Show a switch that sets a value, and its description
        (description lines are automatically split).
        switches should be 10 chars or fewer.
            @param  out     Output stream
            @param  sw      Switch name
            @param  desc    Description
            @param  def     The current default value for the switch
    */
    void show_switch(std::ostream &out, const char* sw, const char* desc,
                unsigned def);

};

#endif
