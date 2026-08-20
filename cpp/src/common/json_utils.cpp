#include "common/json_utils.hpp"
#include <stdexcept>
#include <cctype>
#include <iomanip>

namespace dedup {

// ============================================================================
// JsonValue implementation
// ============================================================================

static JsonValue null_value;

const JsonValue& JsonValue::operator[](const std::string& key) const {
    auto it = obj_val_.find(key);
    if (it == obj_val_.end()) return null_value;
    return it->second;
}

JsonValue& JsonValue::operator[](const std::string& key) {
    if (type_ != Object) {
        type_ = Object;
        obj_val_.clear();
    }
    return obj_val_[key];
}

bool JsonValue::has(const std::string& key) const {
    return type_ == Object && obj_val_.find(key) != obj_val_.end();
}

void JsonValue::serialize(std::ostream& os, int indent, int depth) const {
    std::string pad = indent >= 0 ? std::string(depth * indent, ' ') : "";
    std::string pad_inner = indent >= 0 ? std::string((depth + 1) * indent, ' ') : "";
    std::string nl = indent >= 0 ? "\n" : "";

    switch (type_) {
        case Null:
            os << "null";
            break;
        case Boolean:
            os << (bool_val_ ? "true" : "false");
            break;
        case Number:
            if (num_val_ == static_cast<int64_t>(num_val_)) {
                os << static_cast<int64_t>(num_val_);
            } else {
                os << std::setprecision(15) << num_val_;
            }
            break;
        case String:
            os << '"';
            for (char c : str_val_) {
                switch (c) {
                    case '"': os << "\\\""; break;
                    case '\\': os << "\\\\"; break;
                    case '\n': os << "\\n"; break;
                    case '\r': os << "\\r"; break;
                    case '\t': os << "\\t"; break;
                    default: os << c;
                }
            }
            os << '"';
            break;
        case Array:
            if (arr_val_.empty()) {
                os << "[]";
            } else {
                os << "[" << nl;
                for (size_t i = 0; i < arr_val_.size(); ++i) {
                    os << pad_inner;
                    arr_val_[i].serialize(os, indent, depth + 1);
                    if (i < arr_val_.size() - 1) os << ",";
                    os << nl;
                }
                os << pad << "]";
            }
            break;
        case Object:
            if (obj_val_.empty()) {
                os << "{}";
            } else {
                os << "{" << nl;
                size_t i = 0;
                for (const auto& [key, val] : obj_val_) {
                    os << pad_inner << '"' << key << "\": ";
                    val.serialize(os, indent, depth + 1);
                    if (i < obj_val_.size() - 1) os << ",";
                    os << nl;
                    ++i;
                }
                os << pad << "}";
            }
            break;
    }
}

std::string JsonValue::to_string(int indent) const {
    std::ostringstream os;
    serialize(os, indent, 0);
    return os.str();
}

// ============================================================================
// JSON Parser
// ============================================================================

class JsonParser {
public:
    explicit JsonParser(const std::string& str) : str_(str), pos_(0) {}

    JsonValue parse() {
        skip_whitespace();
        JsonValue result = parse_value();
        skip_whitespace();
        if (pos_ < str_.size()) {
            throw std::runtime_error("Unexpected characters after JSON");
        }
        return result;
    }

private:
    const std::string& str_;
    size_t pos_;

    void skip_whitespace() {
        while (pos_ < str_.size() && std::isspace(str_[pos_])) {
            ++pos_;
        }
    }

    char peek() const {
        return pos_ < str_.size() ? str_[pos_] : '\0';
    }

    char next() {
        return pos_ < str_.size() ? str_[pos_++] : '\0';
    }

    void expect(char c) {
        if (next() != c) {
            throw std::runtime_error(std::string("Expected '") + c + "'");
        }
    }

    JsonValue parse_value() {
        skip_whitespace();
        char c = peek();

        if (c == '"') return parse_string();
        if (c == '[') return parse_array();
        if (c == '{') return parse_object();
        if (c == 't' || c == 'f') return parse_bool();
        if (c == 'n') return parse_null();
        if (c == '-' || std::isdigit(c)) return parse_number();

        throw std::runtime_error("Unexpected character in JSON");
    }

    JsonValue parse_string() {
        expect('"');
        std::string result;
        while (peek() != '"') {
            char c = next();
            if (c == '\\') {
                c = next();
                switch (c) {
                    case '"': result += '"'; break;
                    case '\\': result += '\\'; break;
                    case 'n': result += '\n'; break;
                    case 'r': result += '\r'; break;
                    case 't': result += '\t'; break;
                    default: result += c;
                }
            } else {
                result += c;
            }
        }
        expect('"');
        return JsonValue(result);
    }

    JsonValue parse_number() {
        size_t start = pos_;
        if (peek() == '-') ++pos_;
        while (std::isdigit(peek())) ++pos_;
        if (peek() == '.') {
            ++pos_;
            while (std::isdigit(peek())) ++pos_;
        }
        if (peek() == 'e' || peek() == 'E') {
            ++pos_;
            if (peek() == '+' || peek() == '-') ++pos_;
            while (std::isdigit(peek())) ++pos_;
        }
        return JsonValue(std::stod(str_.substr(start, pos_ - start)));
    }

    JsonValue parse_bool() {
        if (str_.substr(pos_, 4) == "true") {
            pos_ += 4;
            return JsonValue(true);
        }
        if (str_.substr(pos_, 5) == "false") {
            pos_ += 5;
            return JsonValue(false);
        }
        throw std::runtime_error("Invalid boolean");
    }

    JsonValue parse_null() {
        if (str_.substr(pos_, 4) == "null") {
            pos_ += 4;
            return JsonValue();
        }
        throw std::runtime_error("Invalid null");
    }

    JsonValue parse_array() {
        expect('[');
        std::vector<JsonValue> arr;
        skip_whitespace();
        if (peek() != ']') {
            arr.push_back(parse_value());
            skip_whitespace();
            while (peek() == ',') {
                ++pos_;
                arr.push_back(parse_value());
                skip_whitespace();
            }
        }
        expect(']');
        return JsonValue(std::move(arr));
    }

    JsonValue parse_object() {
        expect('{');
        std::unordered_map<std::string, JsonValue> obj;
        skip_whitespace();
        if (peek() != '}') {
            auto key = parse_string().as_string();
            skip_whitespace();
            expect(':');
            obj[key] = parse_value();
            skip_whitespace();
            while (peek() == ',') {
                ++pos_;
                skip_whitespace();
                key = parse_string().as_string();
                skip_whitespace();
                expect(':');
                obj[key] = parse_value();
                skip_whitespace();
            }
        }
        expect('}');
        return JsonValue(std::move(obj));
    }
};

JsonValue parse_json(const std::string& json_str) {
    JsonParser parser(json_str);
    return parser.parse();
}

JsonValue load_json(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open JSON file: " + filepath);
    }
    std::ostringstream ss;
    ss << file.rdbuf();
    return parse_json(ss.str());
}

void save_json(const JsonValue& json, const std::string& filepath, int indent) {
    std::ofstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open JSON file for writing: " + filepath);
    }
    file << json.to_string(indent);
}

// ============================================================================
// Specialized loaders
// ============================================================================

std::unordered_map<std::string, std::vector<ReadMetadata>>
load_length_bins(const std::string& filepath) {
    JsonValue json = load_json(filepath);
    std::unordered_map<std::string, std::vector<ReadMetadata>> bins;

    for (const auto& [bin_id, reads_json] : json.as_object()) {
        std::vector<ReadMetadata> reads;
        for (const auto& read_json : reads_json.as_array()) {
            ReadMetadata meta;
            meta.read_id = read_json["read_id"].as_string();
            meta.read_length = read_json["read_length"].as_size_t();
            reads.push_back(std::move(meta));
        }
        bins[bin_id] = std::move(reads);
    }

    return bins;
}

void save_length_bins(
    const std::unordered_map<std::string, std::vector<ReadMetadata>>& bins,
    const std::string& filepath
) {
    JsonValue json = JsonValue::make_object();

    for (const auto& [bin_id, reads] : bins) {
        JsonValue arr = JsonValue::make_array();
        for (const auto& meta : reads) {
            JsonValue obj = JsonValue::make_object();
            obj["read_id"] = meta.read_id;
            obj["read_length"] = meta.read_length;
            arr.array().push_back(std::move(obj));
        }
        json[bin_id] = std::move(arr);
    }

    save_json(json, filepath);
}

std::vector<ReadMetadata> load_metadata_list(const std::string& filepath) {
    JsonValue json = load_json(filepath);
    std::vector<ReadMetadata> metadata;

    for (const auto& item : json.as_array()) {
        ReadMetadata meta;
        meta.read_id = item["read_id"].as_string();
        meta.read_length = item["read_length"].as_size_t();
        metadata.push_back(std::move(meta));
    }

    return metadata;
}

void save_metadata_list(
    const std::vector<ReadMetadata>& metadata,
    const std::string& filepath
) {
    JsonValue arr = JsonValue::make_array();

    for (const auto& meta : metadata) {
        JsonValue obj = JsonValue::make_object();
        obj["read_id"] = meta.read_id;
        obj["read_length"] = meta.read_length;
        arr.array().push_back(std::move(obj));
    }

    save_json(arr, filepath);
}

std::unordered_map<std::string, std::vector<std::string>>
load_clusters(const std::string& filepath) {
    JsonValue json = load_json(filepath);
    std::unordered_map<std::string, std::vector<std::string>> clusters;

    for (const auto& [cluster_id, reads_json] : json.as_object()) {
        std::vector<std::string> reads;
        for (const auto& read_json : reads_json.as_array()) {
            reads.push_back(read_json.as_string());
        }
        clusters[cluster_id] = std::move(reads);
    }

    return clusters;
}

void save_clusters(
    const std::unordered_map<std::string, std::vector<std::string>>& clusters,
    const std::string& filepath
) {
    JsonValue json = JsonValue::make_object();

    for (const auto& [cluster_id, reads] : clusters) {
        JsonValue arr = JsonValue::make_array();
        for (const auto& read_id : reads) {
            arr.array().push_back(JsonValue(read_id));
        }
        json[cluster_id] = std::move(arr);
    }

    save_json(json, filepath);
}

}  // namespace dedup
