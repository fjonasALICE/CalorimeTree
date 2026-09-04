#ifndef _MCUTILS_
#define _MCUTILS_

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

inline void PrintMCTag(uint16_t tag)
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

// Mutually exclusive cluster origin for QA (bits overlap; merged/converted take priority).
enum class ExclusiveClusterOrigin : int {
  kMergedPi0 = 0,
  kMergedEta,
  kConverted,
  kDirectPrompt,
  kFragmentation,
  kPi0Decay,
  kEtaDecay,
  kOtherDecay,
  kUnknown,
  kNOrigins
};

inline ExclusiveClusterOrigin GetExclusiveClusterOrigin(uint16_t tag)
{
  if (CheckTagBit(tag, ClusterOrigin::kMergedPi0))
    return ExclusiveClusterOrigin::kMergedPi0;
  if (CheckTagBit(tag, ClusterOrigin::kMergedEta))
    return ExclusiveClusterOrigin::kMergedEta;
  if (CheckTagBit(tag, ClusterOrigin::kConvertedPhoton))
    return ExclusiveClusterOrigin::kConverted;
  if (CheckTagBit(tag, ClusterOrigin::kDirectPromptPhoton))
    return ExclusiveClusterOrigin::kDirectPrompt;
  if (CheckTagBit(tag, ClusterOrigin::kFragmentationPhoton))
    return ExclusiveClusterOrigin::kFragmentation;
  if (CheckTagBit(tag, ClusterOrigin::kDecayPhotonPi0))
    return ExclusiveClusterOrigin::kPi0Decay;
  if (CheckTagBit(tag, ClusterOrigin::kDecayPhotonEta))
    return ExclusiveClusterOrigin::kEtaDecay;
  if (CheckTagBit(tag, ClusterOrigin::kDecayPhoton))
    return ExclusiveClusterOrigin::kOtherDecay;
  return ExclusiveClusterOrigin::kUnknown;
}

inline const char *ExclusiveClusterOriginName(ExclusiveClusterOrigin origin)
{
  switch (origin)
  {
  case ExclusiveClusterOrigin::kMergedPi0:
    return "MergedPi0";
  case ExclusiveClusterOrigin::kMergedEta:
    return "MergedEta";
  case ExclusiveClusterOrigin::kConverted:
    return "Converted";
  case ExclusiveClusterOrigin::kDirectPrompt:
    return "DirectPrompt";
  case ExclusiveClusterOrigin::kFragmentation:
    return "Fragmentation";
  case ExclusiveClusterOrigin::kPi0Decay:
    return "Pi0Decay";
  case ExclusiveClusterOrigin::kEtaDecay:
    return "EtaDecay";
  case ExclusiveClusterOrigin::kOtherDecay:
    return "OtherDecay";
  case ExclusiveClusterOrigin::kUnknown:
  default:
    return "Unknown";
  }
}

inline const char *ExclusiveClusterOriginLabel(ExclusiveClusterOrigin origin)
{
  switch (origin)
  {
  case ExclusiveClusterOrigin::kMergedPi0:
    return "Merged #pi^{0}";
  case ExclusiveClusterOrigin::kMergedEta:
    return "Merged #eta";
  case ExclusiveClusterOrigin::kConverted:
    return "Converted";
  case ExclusiveClusterOrigin::kDirectPrompt:
    return "Direct prompt";
  case ExclusiveClusterOrigin::kFragmentation:
    return "Fragmentation";
  case ExclusiveClusterOrigin::kPi0Decay:
    return "#pi^{0} decay";
  case ExclusiveClusterOrigin::kEtaDecay:
    return "#eta decay";
  case ExclusiveClusterOrigin::kOtherDecay:
    return "Other decay";
  case ExclusiveClusterOrigin::kUnknown:
  default:
    return "Unknown";
  }
}

inline bool IsPromptPhotonTag(uint16_t tag, bool isParticleOrigin)
{
  if (isParticleOrigin)
  {
    return CheckTagBit(tag, ParticleOrigin::kPromptPhoton) ||
           CheckTagBit(tag, ParticleOrigin::kDirectPromptPhoton) ||
           CheckTagBit(tag, ParticleOrigin::kFragmentationPhoton);
  }
  return CheckTagBit(tag, ClusterOrigin::kPromptPhoton) ||
         CheckTagBit(tag, ClusterOrigin::kDirectPromptPhoton) ||
         CheckTagBit(tag, ClusterOrigin::kFragmentationPhoton);
}

#endif // _MCUTILS_
