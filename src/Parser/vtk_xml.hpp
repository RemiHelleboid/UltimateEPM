#pragma once
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string_view>
#include <type_traits>
#include <vector>

namespace uepm::file {
// Shared XML array encoding for PolyData and UnstructuredGrid. Offsets in raw
// appended data are byte offsets from the underscore, including each length.
class VtkXml {
 public:
    std::ofstream xml;
    VtkXml(const std::filesystem::path& path, const char* type, bool binary) : binary_(binary), type_(type) {
        xml.exceptions(std::ios::badbit | std::ios::failbit);
        xml.open(path, std::ios::binary);
        xml << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "<?xml version=\"1.0\"?>\n<VTKFile type=\"" << type << "\" version=\"1.0\" byte_order=\""
            << (std::endian::native == std::endian::little ? "LittleEndian" : "BigEndian")
            << "\" header_type=\"UInt64\">\n<" << type << ">\n";
    }

    template <class T = double, class F>
    void array(std::string_view name, std::size_t count, F value, int components = 1) {
        const auto type = std::is_same_v<T, double> ? "Float64" : std::is_same_v<T, std::int64_t> ? "Int64" : "UInt8";
        xml << "<DataArray type=\"" << type << "\" Name=\"";
        for (char c : name) {
            if (c == '&') {
                xml << "&amp;";
            } else if (c == '"') {
                xml << "&quot;";
            } else if (c == '<') {
                xml << "&lt;";
            } else {
                xml << c;
            }
        }
        xml << "\" NumberOfComponents=\"" << components << "\" ";
        if (binary_) {
            xml << "format=\"appended\" offset=\"" << bytes_.size() << "\"/>\n";
            append(static_cast<std::uint64_t>(count * components * sizeof(T)));
        } else {
            xml << "format=\"ascii\">\n";
        }
        auto emit = [&](T x) {
            if (binary_) {
                append(x);
            } else {
                xml << +x << ' ';
            }
        };
        for (std::size_t i = 0; i < count; ++i) {
            const auto v = value(i);
            if constexpr (std::is_arithmetic_v<decltype(v)>) {
                emit(static_cast<T>(v));
            } else {
                emit(v.x());
                emit(v.y());
                emit(v.z());
            }
        }
        if (!binary_) {
            xml << "\n</DataArray>\n";
        }
    }

    void finish() {
        xml << "</Piece>\n</" << type_ << ">\n";
        if (binary_) {
            xml << "<AppendedData encoding=\"raw\">_";
            xml.write(bytes_.data(), static_cast<std::streamsize>(bytes_.size()));
            xml << "\n</AppendedData>\n";
        }
        xml << "</VTKFile>\n";
        xml.close();
    }

 private:
    bool              binary_;
    const char*       type_;
    std::vector<char> bytes_;
    template <class T>
    void append(T v) {
        const auto* data = reinterpret_cast<const char*>(&v);
        bytes_.insert(bytes_.end(), data, data + sizeof(T));
    }
};
}  // namespace uepm::file
