# Fortran module dependencies for make (POSIX awk).
#
# usage:  printf '%s\n' "OBJECT SOURCE" ... | awk -f tools/fdeps.awk > deps.mk
#
# Reads one "object source" pair per input line. Each source is scanned for the modules it defines (module, submodule),
# the modules it uses (use) and the files it includes (#include "file" and include 'file'; included files are scanned too,
# to any depth, and are searched for beside the file that includes them). Fortran is not case sensitive, so module
# names are compared in lower case. Writes, for each object,
#
#     object: objects of the modules it uses, the files it includes
#
# A module that none of the listed sources defines (mpi, netcdf, iso_c_binding, ...) gives no prerequisite. Also writes
# DEPS_INCLUDES, the list of every included file: the dependency file itself must be made again when one changes.
# Each included file also gets an empty rule, so that make writes the dependencies again when one is deleted.

function dirname(path) { return (path ~ /\//) ? substr(path, 1, match(path, /\/[^\/]*$/)) : "" }

# First name in s (after optional spaces)
function name(s) { return match(s, /[a-z_][a-z0-9_]*/) ? substr(s, RSTART, RLENGTH) : "" }

function scan(file, obj,    line, low, parts, n, i, s, inc, probe) {
    while ((getline line < file) > 0) {
        low = tolower(line)
        if (low ~ /^[ \t]*#[ \t]*include[ \t]*"/ || low ~ /^[ \t]*include[ \t]*['"]/) {
            inc = line; sub(/^[^'"]*['"]/, "", inc); sub(/['"].*$/, "", inc)
            inc = dirname(file) inc
            if ((getline probe < inc) < 0) continue           # no such file (an include the preprocessor skips)
            close(inc)
            if (!((obj, inc) in included)) {
                included[obj, inc] = 1; includes[obj] = includes[obj] " " inc; all_includes[inc] = 1
                scan(inc, obj)
            }
            continue
        }
        if (low ~ /^[ \t]*#/) continue
        sub(/!.*$/, "", low)                              # comments (a "!" in a string cannot hold a statement we read)
        n = split(low, parts, ";")
        for (i = 1; i <= n; i++) {
            s = parts[i]; sub(/^[ \t]+/, "", s)
            if (s ~ /^module[ \t]+[a-z_][a-z0-9_]*[ \t]*$/) {
                defines[name(substr(s, 7))] = obj
            } else if (s ~ /^submodule[ \t]*\(/) {
                sub(/^submodule[ \t]*\([ \t]*/, "", s); uses[obj] = uses[obj] " " name(s)
            } else if (s ~ /^use[ \t,:]/) {
                if (s ~ /^use[ \t]*,[ \t]*intrinsic/) continue
                sub(/^use/, "", s); sub(/^.*::/, "", s)
                uses[obj] = uses[obj] " " name(s)
            }
        }
    }
    close(file)
}

NF >= 2 { nobj++; objs[nobj] = $1; scan($2, $1) }

END {
    for (k = 1; k <= nobj; k++) {
        obj = objs[k]; out = ""; split("", seen)
        n = split(uses[obj], u, " ")
        for (i = 1; i <= n; i++) {
            if (!(u[i] in defines)) continue
            d = defines[u[i]]
            if (d == obj || (d in seen)) continue
            seen[d] = 1; out = out " " d
        }
        if (out != "" || includes[obj] != "") print obj ":" out includes[obj]
    }
    out = ""
    for (inc in all_includes) { out = out " " inc; print inc ":" }   # empty rule: a deleted file is no error
    print "DEPS_INCLUDES :=" out
}
