#pragma once

#include <zlib.h>
#include <string>
#include <stdexcept>

namespace dedup {

// Input stream wrapper for gzip files
class GzipInputStream {
public:
    explicit GzipInputStream(const std::string& filepath);
    ~GzipInputStream();

    // Disable copy
    GzipInputStream(const GzipInputStream&) = delete;
    GzipInputStream& operator=(const GzipInputStream&) = delete;

    // Move operations
    GzipInputStream(GzipInputStream&& other) noexcept;
    GzipInputStream& operator=(GzipInputStream&& other) noexcept;

    // Read a line (returns false at EOF)
    bool getline(std::string& line);


    // Check if file is open and valid
    bool good() const;

private:
    gzFile file_;
    static constexpr size_t BUFFER_SIZE = 65536;
    char buffer_[BUFFER_SIZE];
    bool eof_;
};

// Output stream wrapper for gzip files
class GzipOutputStream {
public:
    explicit GzipOutputStream(const std::string& filepath);
    ~GzipOutputStream();

    // Disable copy
    GzipOutputStream(const GzipOutputStream&) = delete;
    GzipOutputStream& operator=(const GzipOutputStream&) = delete;

    // Move operations
    GzipOutputStream(GzipOutputStream&& other) noexcept;
    GzipOutputStream& operator=(GzipOutputStream&& other) noexcept;

    // Write raw data
    void write(const std::string& data);

    // Write line with newline
    void writeline(const std::string& line);

    // Flush buffer to file
    void flush();

    // Check if file is open and valid
    bool good() const;

private:
    gzFile file_;
};

// Utility: check if file is gzipped by extension
inline bool is_gzipped(const std::string& filepath) {
    return filepath.size() >= 3 &&
           filepath.substr(filepath.size() - 3) == ".gz";
}

}  // namespace dedup
