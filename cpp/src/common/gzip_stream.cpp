#include "common/gzip_stream.hpp"
#include <cstring>

namespace dedup {

// ============================================================================
// GzipInputStream
// ============================================================================

GzipInputStream::GzipInputStream(const std::string& filepath)
    : file_(nullptr), eof_(false) {
    file_ = gzopen(filepath.c_str(), "rb");
    if (!file_) {
        throw std::runtime_error("Failed to open gzip file for reading: " + filepath);
    }
}

GzipInputStream::~GzipInputStream() {
    if (file_) {
        gzclose(file_);
    }
}

GzipInputStream::GzipInputStream(GzipInputStream&& other) noexcept
    : file_(other.file_), eof_(other.eof_) {
    other.file_ = nullptr;
    other.eof_ = true;
}

GzipInputStream& GzipInputStream::operator=(GzipInputStream&& other) noexcept {
    if (this != &other) {
        if (file_) {
            gzclose(file_);
        }
        file_ = other.file_;
        eof_ = other.eof_;
        other.file_ = nullptr;
        other.eof_ = true;
    }
    return *this;
}

bool GzipInputStream::getline(std::string& line) {
    if (eof_ || !file_) {
        return false;
    }

    line.clear();

    while (true) {
        char* result = gzgets(file_, buffer_, BUFFER_SIZE);
        if (!result) {
            eof_ = true;
            return !line.empty();
        }

        size_t len = std::strlen(buffer_);
        if (len == 0) {
            eof_ = true;
            return !line.empty();
        }

        // Check if we got a complete line (ends with newline)
        bool complete = (buffer_[len - 1] == '\n');
        if (complete) {
            len--;  // Remove newline
            if (len > 0 && buffer_[len - 1] == '\r') {
                len--;  // Remove carriage return (Windows line endings)
            }
        }

        line.append(buffer_, len);

        if (complete) {
            return true;
        }
        // Line was longer than buffer, continue reading
    }
}

bool GzipInputStream::good() const {
    return file_ != nullptr && !eof_;
}

// ============================================================================
// GzipOutputStream
// ============================================================================

GzipOutputStream::GzipOutputStream(const std::string& filepath)
    : file_(nullptr) {
    file_ = gzopen(filepath.c_str(), "wb");
    if (!file_) {
        throw std::runtime_error("Failed to open gzip file for writing: " + filepath);
    }
}

GzipOutputStream::~GzipOutputStream() {
    if (file_) {
        gzclose(file_);
    }
}

GzipOutputStream::GzipOutputStream(GzipOutputStream&& other) noexcept
    : file_(other.file_) {
    other.file_ = nullptr;
}

GzipOutputStream& GzipOutputStream::operator=(GzipOutputStream&& other) noexcept {
    if (this != &other) {
        if (file_) {
            gzclose(file_);
        }
        file_ = other.file_;
        other.file_ = nullptr;
    }
    return *this;
}

void GzipOutputStream::write(const std::string& data) {
    if (!file_) {
        throw std::runtime_error("Cannot write to closed gzip file");
    }
    int written = gzwrite(file_, data.c_str(), static_cast<unsigned>(data.size()));
    if (written == 0 && !data.empty()) {
        throw std::runtime_error("Failed to write to gzip file");
    }
}

void GzipOutputStream::writeline(const std::string& line) {
    write(line);
    write("\n");
}

void GzipOutputStream::flush() {
    if (file_) {
        gzflush(file_, Z_SYNC_FLUSH);
    }
}

bool GzipOutputStream::good() const {
    return file_ != nullptr;
}

}  // namespace dedup
