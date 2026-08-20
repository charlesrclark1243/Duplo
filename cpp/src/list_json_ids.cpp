// list_json_ids - print identifiers out of the pipeline's JSON files.
//
// The bin-dispatch shell scripts need a plain list of ids on stdout to feed GNU parallel.
// They previously used inline `python3 -c` for this, which meant an interpreter startup purely
// to read a file the C++ side already knows how to parse. This exposes the existing
// json_utils parser as a CLI so the shell glue stays shell and the parsing stays C++.
//
//   --field NAME   print each element of the top-level array NAME   (split_bins.json)
//   --flatten      print every element of every value of a top-level object of arrays
//                  ({parent: [sub_bin, ...]} -> one sub_bin per line)
//   --count-keys   print the number of top-level keys (0 = nothing to do)
#include "common/json_utils.hpp"
#include <iostream>
#include <string>
#include <getopt.h>

int main(int argc, char* argv[]) {
    std::string json_path, field, mode;
    static struct option opts[] = {
        {"json",       required_argument, nullptr, 'j'},
        {"field",      required_argument, nullptr, 'f'},
        {"flatten",    no_argument,       nullptr, 'F'},
        {"count-keys", no_argument,       nullptr, 'c'},
        {"help",       no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };
    int opt;
    while ((opt = getopt_long(argc, argv, "j:f:Fch", opts, nullptr)) != -1) {
        switch (opt) {
            case 'j': json_path = optarg; break;
            case 'f': field = optarg; mode = "field"; break;
            case 'F': mode = "flatten"; break;
            case 'c': mode = "count"; break;
            default:
                std::cerr << "Usage: " << argv[0]
                          << " --json FILE (--field NAME | --flatten | --count-keys)\n";
                return 1;
        }
    }
    if (json_path.empty() || mode.empty()) {
        std::cerr << "Usage: " << argv[0]
                  << " --json FILE (--field NAME | --flatten | --count-keys)\n";
        return 1;
    }

    try {
        auto j = dedup::load_json(json_path);
        if (mode == "count") {
            std::cout << (j.type() == dedup::JsonValue::Object ? j.as_object().size() : 0) << "\n";
        } else if (mode == "field") {
            // Absent or non-array field prints nothing: callers treat empty output as "no work",
            // matching the previous data.get(field, []) behaviour.
            if (j.has(field) && j[field].type() == dedup::JsonValue::Array)
                for (const auto& v : j[field].as_array()) std::cout << v.as_string() << "\n";
        } else {
            if (j.type() == dedup::JsonValue::Object)
                for (const auto& [k, v] : j.as_object()) {
                    (void)k;
                    if (v.type() == dedup::JsonValue::Array)
                        for (const auto& e : v.as_array()) std::cout << e.as_string() << "\n";
                }
        }
    } catch (const std::exception& e) {
        std::cerr << "Error reading " << json_path << ": " << e.what() << "\n";
        return 1;
    }
    return 0;
}
