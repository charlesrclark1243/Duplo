#pragma once

#include "common/types.hpp"
#include <string>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <sstream>

namespace dedup {

// ============================================================================
// Minimal JSON implementation (no external dependency)
// Supports: objects, arrays, strings, numbers, booleans, null
// ============================================================================

class JsonValue {
public:
    enum Type { Null, Boolean, Number, String, Array, Object };

    JsonValue() : type_(Null) {}
    JsonValue(bool b) : type_(Boolean), bool_val_(b) {}
    JsonValue(int n) : type_(Number), num_val_(n) {}
    JsonValue(size_t n) : type_(Number), num_val_(static_cast<double>(n)) {}
    JsonValue(double n) : type_(Number), num_val_(n) {}
    JsonValue(const std::string& s) : type_(String), str_val_(s) {}
    JsonValue(const char* s) : type_(String), str_val_(s) {}
    JsonValue(std::vector<JsonValue> arr) : type_(Array), arr_val_(std::move(arr)) {}
    JsonValue(std::unordered_map<std::string, JsonValue> obj) : type_(Object), obj_val_(std::move(obj)) {}

    Type type() const { return type_; }

    // Accessors
    bool as_bool() const { return bool_val_; }
    double as_number() const { return num_val_; }
    int as_int() const { return static_cast<int>(num_val_); }
    size_t as_size_t() const { return static_cast<size_t>(num_val_); }
    const std::string& as_string() const { return str_val_; }
    const std::vector<JsonValue>& as_array() const { return arr_val_; }
    const std::unordered_map<std::string, JsonValue>& as_object() const { return obj_val_; }

    // Mutable accessors for building
    std::vector<JsonValue>& array() { return arr_val_; }
    std::unordered_map<std::string, JsonValue>& object() { return obj_val_; }

    // Object access
    const JsonValue& operator[](const std::string& key) const;
    JsonValue& operator[](const std::string& key);
    bool has(const std::string& key) const;

    // Array access
    const JsonValue& operator[](size_t idx) const { return arr_val_[idx]; }
    JsonValue& operator[](size_t idx) { return arr_val_[idx]; }
    size_t size() const { return type_ == Array ? arr_val_.size() : obj_val_.size(); }

    // Serialization
    std::string to_string(int indent = -1) const;

    // Static factory
    static JsonValue make_array() { return JsonValue(std::vector<JsonValue>{}); }
    static JsonValue make_object() { return JsonValue(std::unordered_map<std::string, JsonValue>{}); }

private:
    Type type_;
    bool bool_val_ = false;
    double num_val_ = 0.0;
    std::string str_val_;
    std::vector<JsonValue> arr_val_;
    std::unordered_map<std::string, JsonValue> obj_val_;

    void serialize(std::ostream& os, int indent, int depth) const;
};

// ============================================================================
// JSON parsing and loading
// ============================================================================

// Parse JSON from string
JsonValue parse_json(const std::string& json_str);

// Load JSON from file
JsonValue load_json(const std::string& filepath);

// Save JSON to file
void save_json(const JsonValue& json, const std::string& filepath, int indent = 4);

// ============================================================================
// Specialized loaders for Dedup2 data structures
// ============================================================================

// Load length bins from JSON: {bin_id: [{read_id, read_length}, ...], ...}
std::unordered_map<std::string, std::vector<ReadMetadata>>
load_length_bins(const std::string& filepath);

// Save length bins to JSON
void save_length_bins(
    const std::unordered_map<std::string, std::vector<ReadMetadata>>& bins,
    const std::string& filepath
);

// Load flat metadata list: [{read_id, read_length}, ...]
std::vector<ReadMetadata> load_metadata_list(const std::string& filepath);

// Save flat metadata list
void save_metadata_list(
    const std::vector<ReadMetadata>& metadata,
    const std::string& filepath
);

// Load clusters from JSON: {cluster_id: [read_id, ...], ...}
std::unordered_map<std::string, std::vector<std::string>>
load_clusters(const std::string& filepath);

// Save clusters to JSON
void save_clusters(
    const std::unordered_map<std::string, std::vector<std::string>>& clusters,
    const std::string& filepath
);

}  // namespace dedup
