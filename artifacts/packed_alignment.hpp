#ifndef VG_PACKED_ALIGNMENT_HPP_INCLUDED
#define VG_PACKED_ALIGNMENT_HPP_INCLUDED

/** \file
 * An alignment of a read held small, for the many that are held at once.
 */

#include <cstdint>
#include <memory>
#include <string>

#include <vg/vg.pb.h>

namespace vg {

using namespace std;

/// The bases and qualities of a read, held once for all of its alignments.
struct ReadBases {
    string sequence;
    string quality;
};

/// A record of a read, without where it is aligned: the read's name and bases and the mapping quality.
struct ReadRecord {
    string name;
    shared_ptr<const ReadBases> bases;
    int32_t mapping_quality = 0;

    ReadRecord() = default;
    explicit ReadRecord(const Alignment& read)
        : name(read.name()), bases(make_shared<const ReadBases>(ReadBases{read.sequence(), read.quality()})),
          mapping_quality(read.mapping_quality()) {}
};

/**
 * An alignment as its message is written, but for the read's bases and qualities, which it shares
 * with the read's other alignments. An `Alignment` has an object for each edit, so that of a long
 * read takes several times its bases.
 */
class PackedAlignment {
public:
    /// Pack `alignment`. Its bases and qualities are `bases` where they are the same, and otherwise
    /// kept apart.
    explicit PackedAlignment(Alignment alignment, shared_ptr<const ReadBases> bases = nullptr);

    /// The alignment that was packed.
    Alignment unpack() const;

    /// Its score, and whether it aligns anything, without unpacking it.
    int32_t score() const { return aligned_score; }
    bool aligned() const { return has_path; }

    /// The bytes it takes, but for the shared bases.
    size_t bytes() const { return sizeof(*this) + rest.capacity(); }

private:
    shared_ptr<const ReadBases> bases;
    string rest;
    int32_t aligned_score = 0;
    bool has_path = false;
};

}

#endif
