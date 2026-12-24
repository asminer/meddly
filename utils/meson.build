
help_lib = static_library('help',
    sources: 'help.cc',
    dependencies: [ gmp_dep, meddly_dep ],
    install: false
)

help_dep = declare_dependency(
    dependencies: [ gmp_dep, meddly_dep ],
    include_directories: meddly_inc,
    link_with: help_lib
)

######################################################################

randomize_lib = static_library('randomize',
    sources: 'randomize.cc',
    dependencies: [ gmp_dep, meddly_dep ],
    install: false
)

randomize_dep = declare_dependency(
    dependencies: [ gmp_dep, meddly_dep ],
    include_directories: meddly_inc,
    link_with: randomize_lib
)

######################################################################


reporting_lib = static_library('reporting',
    sources: 'reporting.cc',
    dependencies: [ meddly_dep ],
    install: false
)

reporting_dep = declare_dependency(
    dependencies: [ meddly_dep ],
    include_directories: meddly_inc,
    link_with: reporting_lib
)

######################################################################

simple_model_lib = static_library('simple_model',
    sources: 'simple_model.cc',
    dependencies: [ gmp_dep, meddly_dep ],
    install: false
)

simple_model_dep = declare_dependency(
    dependencies: [ gmp_dep, meddly_dep ],
    include_directories: meddly_inc,
    link_with: simple_model_lib
)

######################################################################

zstream_lib = static_library('zstream',
    sources: 'zstream.cc',
    dependencies: [ gmp_dep, meddly_dep ],
    install: false
)

zstream_dep = declare_dependency(
    dependencies: meddly_dep,
    include_directories: meddly_inc,
    link_with: zstream_lib
)

######################################################################

rsgen_model_lib = static_library('rsgen_model',
    sources: 'rsgen_model.cc',
    dependencies: [ gmp_dep, zstream_dep, meddly_dep, help_dep ],
    install: false
)

rsgen_model_dep = declare_dependency(
    dependencies: [ gmp_dep, zstream_dep, meddly_dep, help_dep ],
    include_directories: meddly_inc,
    link_with: rsgen_model_lib
)

######################################################################

cnstr_model_lib = static_library('cnstr_model',
    sources: 'cnstr_model.cc',
    dependencies: [ gmp_dep, zstream_dep, meddly_dep, help_dep ],
    install: false
)

cnstr_model_dep = declare_dependency(
    dependencies: [ gmp_dep, zstream_dep, meddly_dep, help_dep ],
    include_directories: meddly_inc,
    link_with: cnstr_model_lib
)

