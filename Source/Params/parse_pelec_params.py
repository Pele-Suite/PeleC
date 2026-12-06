#!/usr/bin/env python


# This script parses the list of C++ runtime parameters and writes the
# necessary header files to make them available in PeleC's C++ routines
#
# parameters have the format:
#
#   name  type  default
#
# the first three (name, type, default) are mandatory:
#
#   name: the name of the parameter.  This will be the same name as the
#     variable in C++ unless a pair is specified as (name, cpp_name)
#
#   type: the C++ data type (int, Real, string)
#
#   default: the default value.  If specified as a pair, (a, b), then
#     the first value is the normal default and the second is for
#     debug mode (#ifdef AMREX_DEBUG)
#
# Any line beginning with a "#" is ignored
#
# Commands begin with a "@":
#
#    @namespace: sets the namespace that these will be under (see below),
#      then the C++ class name and the keyword "static": the parameters are
#      static members of that class (the queries run in a static function)
#
#      e.g. @namespace pelec PeleC static
#
# Note: categories listed in the input file aren't used for code generation
# but are used for the documentation generation
#
#
# For a namespace, name, we write out:
#
#   -- name_params.H  (for pelec, included in PeleC.H):
#      declares the static variables of the PeleC class, inline with their
#      defaults (so no separate definitions are needed)
#
#   -- name_queries.H  (for pelec, included in PeleC.cpp):
#      does the parmparse query to override the default in C++
#

import argparse
import re
import sys

CWARNING = """
// This file is automatically created by parse_pelec_params.py.  To update
// or add runtime parameters, please edit _cpp_parameters and then run
// mk_params.sh\n
"""

param_include_dir = "param_includes/"


class Param(object):
    """the basic parameter class.  For each parameter, we hold the name,
    type, and default.  For some parameters, we also take a second
    value of the default, for use in debug mode (delimited via
    #ifdef AMREX_DEBUG)

    """

    def __init__(
        self,
        name,
        dtype,
        default,
        cpp_var_name=None,
        namespace=None,
        debug_default=None,
        ifdef=None,
    ):

        self.name = name
        self.dtype = dtype
        self.default = default
        self.cpp_var_name = cpp_var_name

        self.namespace = namespace

        self.debug_default = debug_default

        if ifdef == "None":
            self.ifdef = None
        else:
            self.ifdef = ifdef

    def get_type(self):
        types = {
            "int": "int",
            "Real": "amrex::Real",
            "string": "std::string",
            "bool": "bool",
            "dim_array": "amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>",
        }
        if self.dtype not in types:
            sys.exit("invalid data type for parameter {}".format(self.name))
        return types[self.dtype]

    def get_initializer(self, value):
        if self.dtype == "string" and value == '""':
            return ""
        if self.dtype == "dim_array":
            return " = {{{}}}".format(value)
        return " = {}".format(value)

    def get_query_string(self, language):
        # this is the line that queries the ParmParse object to get
        # the value of the runtime parameter from the inputs file.
        # This goes into pelec_queries.H included into PeleC.cpp

        ostr = ""
        if self.ifdef is not None:
            ostr += "#ifdef {}\n".format(self.ifdef)

        if language == "C++":
            if self.dtype == "dim_array":
                ostr += "{{\n  amrex::Vector<amrex::Real> tmp(AMREX_SPACEDIM, {});\n".format(
                    self.default
                )
                ostr += '  pp.queryarr("{}", tmp, 0, AMREX_SPACEDIM);\n'.format(
                    self.name
                )
                ostr += "  for (int i = 0; i < tmp.size(); i++) {{\n    {}[i] = tmp[i];\n  }}\n".format(
                    self.cpp_var_name
                )
                ostr += "}\n"
            else:
                ostr += 'pp.query("{}", {});\n'.format(self.name, self.cpp_var_name)
        else:
            sys.exit("invalid language choice in get_query_string")

        if self.ifdef is not None:
            ostr += "#endif\n".format(self.ifdef)

        return ostr

    def get_decl_string(self):
        # this is the line that goes into pelec_params.H included
        # into PeleC.H: the declaration, with the default

        decl = "static inline {} {}".format(self.get_type(), self.cpp_var_name)

        def line(value):
            return "{}{};\n".format(decl, self.get_initializer(value))

        ostr = ""
        if self.ifdef is not None:
            ostr += "#ifdef {}\n".format(self.ifdef)

        if self.debug_default is not None:
            ostr += "#ifdef AMREX_DEBUG\n"
            ostr += line(self.debug_default)
            ostr += "#else\n"
            ostr += line(self.default)
            ostr += "#endif\n"
        else:
            ostr += line(self.default)

        if self.ifdef is not None:
            ostr += "#endif\n"

        return ostr


def parse_params(infile):

    params = []

    namespace = None

    try:
        f = open(infile)
    except IOError:
        sys.exit("error opening the input file")

    for line in f:
        if line[0] == "#":
            continue

        if line.strip() == "":
            continue

        if line[0] == "@":
            # this is a command
            cmd, value = line.split(":")
            if cmd == "@namespace":
                fields = value.split()
                namespace = fields[0]
                # The queries run in a static function (PeleC::read_params),
                # so the parameters must be static members
                if "static" not in fields[2:]:
                    sys.exit(f"@namespace {namespace}: parameters must be static")

            else:
                sys.exit("invalid command")

            continue

        # this splits the line into separate fields.  A field is a
        # single word or a pair in parentheses like "(a, b)"
        fields = re.findall(r"[\w\"\+\.-]+|\([\w+\.-]+\s*,\s*[\w\+\.-]+\)", line)

        name = fields[0]
        if name[0] == "(":
            name, cpp_var_name = re.findall(r"\w+", name)
        else:
            cpp_var_name = name

        dtype = fields[1]

        default = fields[2]
        if default[0] == "(":
            default, debug_default = re.findall(r"\w+", default)
        else:
            debug_default = None

        try:
            ifdef = fields[4]
        except IndexError:
            ifdef = None

        if namespace is None:
            sys.exit("namespace not set")

        params.append(
            Param(
                name,
                dtype,
                default,
                cpp_var_name=cpp_var_name,
                namespace=namespace,
                debug_default=debug_default,
                ifdef=ifdef,
            )
        )

    # output

    # find all the namespaces
    namespaces = list(set([q.namespace for q in params]))

    for nm in namespaces:

        params_nm = [q for q in params if q.namespace == nm]

        # write name_params.H
        try:
            cp = open("{}/{}_params.H".format(param_include_dir, nm), "w")
        except IOError:
            sys.exit("unable to open {}_params.H for writing".format(nm))

        cp.write(CWARNING)

        for p in params_nm:
            cp.write(p.get_decl_string())

        cp.close()

        # write pelec_queries.H
        try:
            cq = open("{}/{}_queries.H".format(param_include_dir, nm), "w")
        except IOError:
            sys.exit("unable to open {}_queries.H for writing".format(nm))

        cq.write(CWARNING)

        for p in params_nm:
            cq.write(p.get_query_string("C++"))

        cq.close()


if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "input_file",
        type=str,
        nargs=1,
        help="input file containing the list of parameters we will define",
    )
    args = parser.parse_args()

    parse_params(args.input_file[0])
