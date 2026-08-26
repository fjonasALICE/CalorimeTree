#include "PlottingClass.h"
#include <cstdint>

enum class ClusterOrigin : uint16_t {
  kUnknown = 0,
  kPhoton,
  kPromptPhoton,
  kDirectPromptPhoton,
  kFragmentationPhoton,
  kDecayPhoton,
  kDecayPhotonPi0,
  kDecayPhotonEta,
  kMergedPi0,
  kMergedEta,
  kConvertedPhoton
};

enum class ParticleOrigin : uint16_t {
  kUnknown = 0,
  kPromptPhoton,
  kDirectPromptPhoton,
  kFragmentationPhoton,
  kDecayPhoton,
  kDecayPhotonPi0,
  kDecayPhotonEta,
  kDecayPhotonOther,
  kPi0
};

template <typename EnumType>
bool CheckTagBit(uint16_t tag, EnumType test)
{
  const uint16_t bit = static_cast<uint16_t>(test);
  return (tag & static_cast<uint16_t>(1u << bit)) != 0;
}

void PrintMCTag(uint16_t tag)
{
  INFO(Form(
    "Tag %u: unknown %d, photon %d, prompt %d, direct prompt %d, frag %d, decay %d, pi0 decay %d, eta decay %d, merged pi0 %d, merged eta %d, conversion %d",
    tag,
    CheckTagBit(tag, ClusterOrigin::kUnknown),
    CheckTagBit(tag, ClusterOrigin::kPhoton),
    CheckTagBit(tag, ClusterOrigin::kPromptPhoton),
    CheckTagBit(tag, ClusterOrigin::kDirectPromptPhoton),
    CheckTagBit(tag, ClusterOrigin::kFragmentationPhoton),
    CheckTagBit(tag, ClusterOrigin::kDecayPhoton),
    CheckTagBit(tag, ClusterOrigin::kDecayPhotonPi0),
    CheckTagBit(tag, ClusterOrigin::kDecayPhotonEta),
    CheckTagBit(tag, ClusterOrigin::kMergedPi0),
    CheckTagBit(tag, ClusterOrigin::kMergedEta),
    CheckTagBit(tag, ClusterOrigin::kConvertedPhoton)))
}
