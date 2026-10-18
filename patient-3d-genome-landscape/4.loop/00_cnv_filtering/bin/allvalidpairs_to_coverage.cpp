#include <algorithm>
#include <array>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: allvalidpairs_to_coverage INPUT OUTPUT_PREFIX "
                     "hg19|hg38\n";
        return 2;
    }

    const std::string input = argv[1];
    const std::string prefix = argv[2];
    const std::string build = argv[3];
    const std::array<std::string, 22> chromosomes = {
        "chr1",  "chr2",  "chr3",  "chr4",  "chr5",  "chr6",
        "chr7",  "chr8",  "chr9",  "chr10", "chr11", "chr12",
        "chr13", "chr14", "chr15", "chr16", "chr17", "chr18",
        "chr19", "chr20", "chr21", "chr22"};
    const std::array<long long, 22> hg19 = {
        249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
        159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
        115169878, 107349540, 102531392, 90354753,  81195210,  78077248,
        59128983,  63025520,  48129895,  51304566};
    const std::array<long long, 22> hg38 = {
        248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
        159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
        114364328, 107043718, 101991189, 90338345,  83257441,  80373285,
        58617616,  64444167,  46709983,  50818468};
    const auto chromosome_lengths = build == "hg38" ? hg38 : hg19;

    std::array<std::vector<long long>, 22> coverage_50kb;
    std::array<std::vector<long long>, 22> coverage_100kb;
    for (int index = 0; index < 22; ++index) {
        coverage_50kb[index].assign(
            (chromosome_lengths[index] + 49999) / 50000, 0);
        coverage_100kb[index].assign(
            (chromosome_lengths[index] + 99999) / 100000, 0);
    }

    std::ifstream stream(input);
    if (!stream) {
        std::cerr << "cannot open " << input << "\n";
        return 1;
    }

    std::string line;
    unsigned long long records = 0;
    unsigned long long canonical_records = 0;
    while (std::getline(stream, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }

        const char *begin = line.data();
        const char *end = begin + line.size();
        const char *tabs[6];
        const char *cursor = begin;
        bool valid = true;
        for (int column = 0; column < 6; ++column) {
            tabs[column] = static_cast<const char *>(
                std::memchr(cursor, '\t', end - cursor));
            if (!tabs[column]) {
                valid = false;
                break;
            }
            cursor = tabs[column] + 1;
        }
        if (!valid) {
            continue;
        }

        const auto chromosome_index = [&](const char *left, const char *right) {
            for (int index = 0; index < 22; ++index) {
                const auto size = chromosomes[index].size();
                if (static_cast<size_t>(right - left) == size &&
                    std::equal(left, right, chromosomes[index].begin())) {
                    return index;
                }
            }
            return -1;
        };
        const auto parse_position = [](const char *left, const char *right) {
            long long value = 0;
            while (left < right && *left >= '0' && *left <= '9') {
                value = value * 10 + (*left - '0');
                ++left;
            }
            return value;
        };

        const int chr1 = chromosome_index(tabs[0] + 1, tabs[1]);
        const int chr2 = chromosome_index(tabs[3] + 1, tabs[4]);
        const long long pos1 = parse_position(tabs[1] + 1, tabs[2]);
        const long long pos2 = parse_position(tabs[4] + 1, tabs[5]);
        ++records;
        if (chr1 < 0 || chr2 < 0) {
            continue;
        }
        ++canonical_records;

        const int b1_50 = pos1 / 50000;
        const int b2_50 = pos2 / 50000;
        const int b1_100 = pos1 / 100000;
        const int b2_100 = pos2 / 100000;
        if (b1_50 >= 0 && b1_50 < static_cast<int>(coverage_50kb[chr1].size()))
            ++coverage_50kb[chr1][b1_50];
        if (b1_100 >= 0 && b1_100 < static_cast<int>(coverage_100kb[chr1].size()))
            ++coverage_100kb[chr1][b1_100];
        if ((chr2 != chr1 || b2_50 != b1_50) && b2_50 >= 0 &&
            b2_50 < static_cast<int>(coverage_50kb[chr2].size()))
            ++coverage_50kb[chr2][b2_50];
        if ((chr2 != chr1 || b2_100 != b1_100) && b2_100 >= 0 &&
            b2_100 < static_cast<int>(coverage_100kb[chr2].size()))
            ++coverage_100kb[chr2][b2_100];
    }

    for (const int resolution : {50000, 100000}) {
        std::ofstream output(prefix + "_" + std::to_string(resolution) + "bp.tsv");
        output << "chrom\tstart\tend\tcoverage\n";
        for (int index = 0; index < 22; ++index) {
            auto &values = resolution == 50000 ? coverage_50kb[index]
                                               : coverage_100kb[index];
            for (size_t bin = 0; bin < values.size(); ++bin) {
                output << chromosomes[index] << '\t' << bin * resolution << '\t'
                       << (bin + 1) * resolution << '\t' << values[bin] << '\n';
            }
        }
    }

    std::ofstream metadata(prefix + "_metadata.tsv");
    metadata << "input\tbuild\trecords\tcanonical_records\n"
             << input << '\t' << build << '\t' << records << '\t'
             << canonical_records << '\n';
}

