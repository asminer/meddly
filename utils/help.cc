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

#include "utils/help.h"
#include <cstring>

// ******************************************************************

#include <sys/ioctl.h>

namespace HELP {
    inline int term_width()
    {
        struct winsize ws;
        ioctl(0, TIOCGWINSZ, &ws);
        return ws.ws_col;
    }
};

// ******************************************************************

namespace HELP {
    inline const char* basename(const char* path)
    {
        const char* b = path;
        for (; *path; path++) {
            if ('/' == *path) b = path+1;
        }
        return b;
    }
}

// ******************************************************************

inline const char* copy_next_word(const char* line, char* w, unsigned maxw)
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

// ******************************************************************

void HELP::show_section(std::ostream &out, const char* sec)
{
    out << "\n";
    out << sec << "\n";
    out << "\n";
}

// ******************************************************************

void HELP::show_synopsis(std::ostream &out, const char* arg0,
        const char* usage)
{
    if (arg0) {
        show_section(out, "SYNOPSIS");
        out << "    " << basename(arg0) << " " << usage << "\n";
    }
}

// ******************************************************************

void HELP::show_description(std::ostream &out, const char* sec,
        const char* para)
{
    show_section(out, sec);
    char word[40];  // overkill
    int c = 0;
    const unsigned MC = term_width();
    for (;;) {
        para = copy_next_word(para, word, 40);
        if (!para) break;
        unsigned lw = strlen(word);
        if (c + lw + 6 > MC) {
            out << "\n";
            c = 0;
        }
        if (0==c) {
            out << "    " << word;
            c = 4 + lw;
        } else {
            out << " " << word;
            c += lw + 1;
        }
    }
    if (c) out << "\n";
}

// ******************************************************************

void HELP::show_switch(std::ostream &out, const char* sw,
        const char* para, bool def)
{
    if (sw) {
        char swbuf[11];
        for (unsigned i=0; i<10; i++) {
            if (*sw) {
                swbuf[i] = *sw;
                ++sw;
            } else {
                swbuf[i] = ' ';
            }
        }
        swbuf[10] = 0;
        out << "    " << swbuf << " : ";
    } else {
        out << "                 ";
    }
    char word[40];
    int c = 0;
    const char* lastword = def ? "(default)" : nullptr;
    const unsigned MC = term_width();
    for (;;) {
        if (!para) break;
        para = copy_next_word(para, word, 40);
        if (!para) {
            if (!lastword) break;
            strncpy(word, lastword, 40);
        }
        unsigned lw = strlen(word);
        if (c + lw + 23 > MC) {
            out << "\n                 ";
            c = 0;
        }
        if (0==c) {
            out << word;
            c = lw;
        } else {
            out << " " << word;
            c += lw + 1;
        }
    }
    out << ".\n";
}

// ******************************************************************

void HELP::show_switch(std::ostream &out, const char* sw,
        const char* para, unsigned def)
{
    if (sw) {
        char swbuf[11];
        for (unsigned i=0; i<10; i++) {
            if (*sw) {
                swbuf[i] = *sw;
                ++sw;
            } else {
                swbuf[i] = ' ';
            }
        }
        swbuf[10] = 0;
        out << "    " << swbuf << " : ";
    } else {
        out << "                 ";
    }
    char word[40];
    int c = 0;
    const unsigned MC = term_width();
    for (;;) {
        if (!para) break;
        para = copy_next_word(para, word, 40);
        if (!para) {
            snprintf(word, 40, "%u", def);
        }
        unsigned lw = strlen(word);
        if (c + lw + 23 > MC) {
            out << "\n                 ";
            c = 0;
        }
        if (0==c) {
            out << word;
            c = lw;
        } else {
            out << " " << word;
            c += lw + 1;
        }
    }
    out << ".\n";
}



