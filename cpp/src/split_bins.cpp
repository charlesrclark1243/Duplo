#include "common/json_utils.hpp"
#include "common/fastq_parser.hpp"
#include <iostream>
#include <filesystem>
#include <algorithm>
#include <random>
#include <getopt.h>

namespace fs = std::filesystem;

namespace dedup {

struct SplitResult {
    // bin_id -> parent bin_id (null string if not split)
    std::unordered_map<std::string, std::string> bin_parents;
    // parent bin_id -> list of child bin_ids
    std::unordered_map<std::string, std::vector<std::string>> split_parents;
    // All output bin IDs
    std::vector<std::string> all_bin_ids;
};

SplitResult split_bins(
    const std::string& bins_json_path,
    const std::string& bins_dir,
    const std::string& out_dir,
    size_t max_bin_size
) {
    SplitResult result;

    // Load length bins metadata
    auto bins = load_length_bins(bins_json_path);

    // Create output directory
    fs::create_directories(out_dir);

    std::cout << "Loaded " << bins.size() << " length bins\n";

    for (const auto& [bin_id, metadata] : bins) {
        size_t bin_size = metadata.size();

        if (bin_size <= max_bin_size) {
            // Small bin: copy FASTQ as-is
            std::string src_path = bins_dir + "/" + bin_id + ".fastq";
            std::string dst_path = out_dir + "/" + bin_id + ".fastq";

            if (fs::exists(src_path)) {
                fs::copy_file(src_path, dst_path, fs::copy_options::overwrite_existing);
            }

            result.bin_parents[bin_id] = "";  // No parent (unsplit)
            result.all_bin_ids.push_back(bin_id);

            std::cout << "  " << bin_id << ": " << bin_size
                      << " reads (no split needed)\n";
        } else {
            // Large bin: split into sub-bins
            size_t num_splits = (bin_size + max_bin_size - 1) / max_bin_size;

            std::cout << "  " << bin_id << ": " << bin_size
                      << " reads -> splitting into " << num_splits << " sub-bins\n";

            // Load reads from the bin FASTQ
            std::string src_path = bins_dir + "/" + bin_id + ".fastq";
            FastqParser parser(src_path);
            auto reads = parser.load_all();

            // Shuffle reads for even distribution
            std::mt19937 rng(42);  // Fixed seed for reproducibility
            std::shuffle(reads.begin(), reads.end(), rng);

            // Create sub-bin writers
            std::vector<std::string> sub_bin_ids;
            std::vector<std::unique_ptr<FastqWriter>> writers;
            for (size_t s = 0; s < num_splits; ++s) {
                std::string sub_id = bin_id + "_s" + std::to_string(s);
                sub_bin_ids.push_back(sub_id);
                std::string out_path = out_dir + "/" + sub_id + ".fastq";
                writers.push_back(std::make_unique<FastqWriter>(out_path, false));
            }

            // Round-robin distribute reads
            for (size_t i = 0; i < reads.size(); ++i) {
                size_t target = i % num_splits;
                writers[target]->write(reads[i]);
            }

            // Flush all writers
            for (auto& w : writers) {
                w->flush();
            }

            // Record split info
            result.split_parents[bin_id] = sub_bin_ids;
            for (const auto& sub_id : sub_bin_ids) {
                result.bin_parents[sub_id] = bin_id;
                result.all_bin_ids.push_back(sub_id);
            }

            for (size_t s = 0; s < num_splits; ++s) {
                size_t count = reads.size() / num_splits + (s < reads.size() % num_splits ? 1 : 0);
                std::cout << "    " << sub_bin_ids[s] << ": " << count << " reads\n";
            }
        }
    }

    // Sort all_bin_ids for deterministic output
    std::sort(result.all_bin_ids.begin(), result.all_bin_ids.end());

    return result;
}

void save_split_json(const SplitResult& result, const std::string& filepath) {
    JsonValue json = JsonValue::make_object();

    // bins: {bin_id: {parent: "..." or null}}
    JsonValue bins_obj = JsonValue::make_object();
    for (const auto& [bin_id, parent] : result.bin_parents) {
        JsonValue entry = JsonValue::make_object();
        if (parent.empty()) {
            entry["parent"] = JsonValue();  // null
        } else {
            entry["parent"] = parent;
        }
        bins_obj[bin_id] = std::move(entry);
    }
    json["bins"] = std::move(bins_obj);

    // split_parents: {parent_id: [child_id, ...]}
    JsonValue split_obj = JsonValue::make_object();
    for (const auto& [parent_id, children] : result.split_parents) {
        JsonValue arr = JsonValue::make_array();
        for (const auto& child : children) {
            arr.array().push_back(JsonValue(child));
        }
        split_obj[parent_id] = std::move(arr);
    }
    json["split_parents"] = std::move(split_obj);

    // all_bin_ids: [...]
    JsonValue ids_arr = JsonValue::make_array();
    for (const auto& id : result.all_bin_ids) {
        ids_arr.array().push_back(JsonValue(id));
    }
    json["all_bin_ids"] = std::move(ids_arr);

    save_json(json, filepath);
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --bins-json FILE    Input length bins JSON\n"
              << "  --bins-dir DIR      Input length bins FASTQ directory\n"
              << "  --out-json FILE     Output split tracking JSON\n"
              << "  --out-dir DIR       Output directory for (split) bin FASTQs\n"
              << "  --max-bin-size INT  Max reads per bin before splitting (default: 25000)\n"
              << "  -h, --help          Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string bins_json, bins_dir, out_json, out_dir;
    size_t max_bin_size = 25000;

    static struct option long_options[] = {
        {"bins-json",     required_argument, nullptr, 'b'},
        {"bins-dir",      required_argument, nullptr, 'd'},
        {"out-json",      required_argument, nullptr, 'o'},
        {"out-dir",       required_argument, nullptr, 'O'},
        {"max-bin-size",  required_argument, nullptr, 'm'},
        {"help",          no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "b:d:o:O:m:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'b': bins_json = optarg; break;
            case 'd': bins_dir = optarg; break;
            case 'o': out_json = optarg; break;
            case 'O': out_dir = optarg; break;
            case 'm': max_bin_size = std::stoul(optarg); break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (bins_json.empty() || bins_dir.empty() || out_json.empty() || out_dir.empty()) {
        std::cerr << "Error: All options are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        std::cout << "Splitting bins (max size: " << max_bin_size << ")...\n";
        auto result = dedup::split_bins(bins_json, bins_dir, out_dir, max_bin_size);

        std::cout << "Writing split tracking JSON to " << out_json << "...\n";
        dedup::save_split_json(result, out_json);

        std::cout << "Split complete!\n";
        std::cout << "  Total output bins: " << result.all_bin_ids.size() << "\n";
        std::cout << "  Split parents: " << result.split_parents.size() << "\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
