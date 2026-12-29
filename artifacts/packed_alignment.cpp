#include "packed_alignment.hpp"

#include <stdexcept>

namespace vg {

using namespace std;

PackedAlignment::PackedAlignment(Alignment alignment, shared_ptr<const ReadBases> bases)
    : bases(std::move(bases)), aligned_score(alignment.score()), has_path(alignment.path().mapping_size() > 0) {
    if (!this->bases || this->bases->sequence != alignment.sequence()
        || this->bases->quality != alignment.quality()) {
        this->bases = make_shared<const ReadBases>(ReadBases{alignment.sequence(), alignment.quality()});
    }
    alignment.clear_sequence();
    alignment.clear_quality();
    if (!alignment.SerializeToString(&rest)) {
        throw std::runtime_error("cannot pack the alignment of read " + alignment.name());
    }
    rest.shrink_to_fit();
}

Alignment PackedAlignment::unpack() const {
    Alignment alignment;
    if (!alignment.ParseFromString(rest)) {
        throw std::runtime_error("cannot unpack an alignment");
    }
    alignment.set_sequence(bases->sequence);
    alignment.set_quality(bases->quality);
    return alignment;
}

}
