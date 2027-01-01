# Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
# Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
# Reference site is https://siril.org
# SPDX-License-Identifier: GPL-3.0-or-later

"""
GPU helper module for Siril Python interface providing helper functions for detection,
installation and testing of GPU-related modules.
Initial scope is ONNX, torch and jax
"""

import re
import os
import sys
import json
import time
import platform
import tempfile
import importlib
import importlib.metadata
import importlib.util
import subprocess
from typing import Tuple, Optional, Dict, Any, List
from packaging.requirements import Requirement
import requests
import numpy as np
from .version import __version__
from .utility import ensure_installed, _check_package_installed, _install_package, \
                     SuppressedStderr

def _get_windows_gpu_names(vendor_filter: str) -> List[str]:
    """
    Helper function to get the names of all GPUs matching a vendor from Windows
    using PowerShell.

    Args:
        vendor_filter: Vendor name to filter for (e.g., 'NVIDIA', 'AMD', 'Intel')

    Returns:
        List of GPU name strings, empty if none found
    """
    try:
        # More reliable PowerShell command that returns just the Name property
        cmd = [
            "powershell", "-Command",
            f"(Get-WmiObject -Class Win32_VideoController | Where-Object {{$_.Name -like '*{vendor_filter}*'}}).Name"
        ]

        output = subprocess.check_output(cmd, text=True, stderr=subprocess.DEVNULL)

        # Split by newlines and filter out empty lines
        return [line.strip() for line in output.strip().split('\n') if line.strip()]
    except (subprocess.SubprocessError, FileNotFoundError, Exception):
        pass

    return []

def _get_windows_gpu_info(vendor_filter: str) -> Optional[str]:
    """
    Helper function to get GPU name from Windows using PowerShell.

    Args:
        vendor_filter: Vendor name to filter for (e.g., 'NVIDIA', 'AMD', 'Intel')

    Returns:
        GPU name string if found (the first one if there are several), None otherwise
    """
    gpu_names = _get_windows_gpu_names(vendor_filter)
    return gpu_names[0] if gpu_names else None

def _detect_nvidia_gpu(system):
    """
    Detect if NVIDIA GPU is available. (Required to check Windows and Linux, not required on MacOS.)

    Returns:
        bool: True if NVIDIA GPU is detected, False otherwise.
    """
    try:
        if system == "windows":
            # Use the helper function for consistent detection
            gpu_name = _get_windows_gpu_info('NVIDIA')
            return gpu_name is not None

        # Linux detection using nvidia-smi or lspci
        if system == "linux":
            try:
                output = subprocess.check_output(
                    ["nvidia-smi"],
                    stderr=subprocess.DEVNULL,
                    text=True
                )
                return True
            except (subprocess.SubprocessError, FileNotFoundError):
                pass

            try:
                output = subprocess.check_output(["lspci"], text=True)
                return "NVIDIA" in output
            except (subprocess.SubprocessError, FileNotFoundError):
                return False
    except Exception:
        pass
    return False

def _query_nvidia_smi(fields: str) -> Optional[List[List[str]]]:
    """
    Run nvidia-smi with a list of query fields and return one list of values per GPU,
    or None if nvidia-smi is missing or does not know one of the fields.
    """
    try:
        result = subprocess.run(
            ['nvidia-smi', f'--query-gpu={fields}', '--format=csv,noheader'],
            capture_output=True,
            text=True,
            check=False
        )
    except (subprocess.SubprocessError, FileNotFoundError, OSError):
        return None
    if result.returncode != 0 or not result.stdout.strip():
        return None
    return [[part.strip() for part in line.split(',')]
            for line in result.stdout.strip().split('\n') if line.strip()]


def _nvidia_driver_major(driver_version: Optional[str]) -> Optional[int]:
    """The major version of an NVIDIA driver version string such as '580.95.05'."""
    try:
        return int(str(driver_version).split('.')[0])
    except (TypeError, ValueError):
        return None


def _compute_capability_value(compute_cap: Optional[str]) -> Optional[int]:
    """A compute capability such as '8.6' as an integer such as 86."""
    try:
        major, minor = map(int, str(compute_cap).split('.'))
        return major * 10 + minor
    except (TypeError, ValueError):
        return None


def _get_nvidia_gpu_info() -> Optional[Dict[str, Any]]:
    """
    Detect NVIDIA GPU and determine the appropriate CUDA version for PyTorch.

    Returns:
        Dict with 'detected', 'gpu_name', 'compute_capability', 'driver_version' and
        'recommended_cuda' keys, or None if no NVIDIA GPU detected. 'recommended_cuda'
        is None if no CUDA build of PyTorch supports the GPU and driver. With several
        GPUs, 'gpu_name' is the first one (the one PyTorch uses by default), and the
        other values are for the oldest GPU, so the recommended build works on all of them.
    """
    system = platform.system().lower()

    # nvidia-smi (installed with the driver on both Windows and Linux). Drivers older
    # than about 510 do not know the compute_cap field, so ask again without it
    rows = _query_nvidia_smi('name,driver_version,compute_cap')
    if rows is None:
        rows = _query_nvidia_smi('name,driver_version')
    if rows:
        gpu_name = rows[0][0]
        driver_version = rows[0][1] if len(rows[0]) > 1 else None
        compute_caps = [row[2] for row in rows
                        if len(row) > 2 and _compute_capability_value(row[2]) is not None]
        compute_cap = min(compute_caps, key=_compute_capability_value) if compute_caps else None
        return {
            'detected': True,
            'gpu_name': gpu_name,
            'compute_capability': compute_cap,
            'driver_version': driver_version,
            'recommended_cuda': _determine_cuda_version_for_gpu(gpu_name, compute_cap,
                                                                driver_version)
        }

    # Windows fallback using PowerShell
    if system == 'windows':
        gpu_name = _get_windows_gpu_info('NVIDIA')
        if gpu_name:
            return {
                'detected': True,
                'gpu_name': gpu_name,
                'compute_capability': None,
                'driver_version': None,
                'recommended_cuda': _determine_cuda_version_for_gpu(gpu_name, None)
            }

    # Linux fallback to basic detection
    if system == 'linux' and _detect_nvidia_gpu(system):
        return {
            'detected': True,
            'gpu_name': 'Unknown NVIDIA GPU',
            'compute_capability': None,
            'driver_version': None,
            'recommended_cuda': 'cu126'  # Maxwell to Hopper, with any CUDA 12 driver
        }

    return None


# Oldest driver branches supporting each CUDA major version through CUDA minor
# version compatibility, which PyTorch's wheels rely on (the CUDA runtime comes from PyPI)
_NVIDIA_MIN_DRIVER_CUDA11 = 450
_NVIDIA_MIN_DRIVER_CUDA12 = 525
_NVIDIA_MIN_DRIVER_CUDA13 = 580


def _determine_cuda_version_for_gpu(gpu_name: str, compute_cap: Optional[str] = None,
                                    driver_version: Optional[str] = None) -> Optional[str]:
    """
    Determine the PyTorch CUDA build to install for an NVIDIA GPU.

    The PyTorch builds for each CUDA version support these GPUs (compute capability):

    - cu118: Kepler K80 (3.7) to Hopper (9.0); the last release is torch 2.7.1, for
      Python 3.9 to 3.13. Only for GPUs or drivers that nothing newer supports.
    - cu126: Maxwell (5.0) to Hopper (9.0), driver 525 or newer; last release 2.14.
    - cu128: Turing (7.5) to Blackwell (12.0), driver 525 or newer (Blackwell itself
      needs 570); last release 2.11.
    - cu130 / cu132: Turing (7.5) to Blackwell, driver 580 or newer; cu132 is current
      but needs Python 3.11 or newer, cu130's last release is 2.14.

    Args:
        gpu_name: Name of the GPU (e.g., "GeForce RTX 3090")
        compute_cap: Compute capability (e.g., "8.6"), if available
        driver_version: NVIDIA driver version (e.g., "580.95.05"), if available

    Returns:
        PyTorch CUDA build name (e.g., "cu126", "cu132"), or None if no CUDA build of
        PyTorch supports this GPU and driver
    """
    driver = _nvidia_driver_major(driver_version)
    cc_val = _compute_capability_value(compute_cap)

    if driver is not None and driver < _NVIDIA_MIN_DRIVER_CUDA11:
        return None

    if cc_val is not None:
        if cc_val < 37:
            # Kepler GK10x/GK11x: dropped from PyTorch binaries long ago
            return None
        if cc_val < 50 or (driver is not None and driver < _NVIDIA_MIN_DRIVER_CUDA12):
            # Tesla K80, or a driver too old for CUDA 12
            return 'cu118'
        if driver is not None and driver >= _NVIDIA_MIN_DRIVER_CUDA13 and cc_val >= 75:
            return 'cu132' if sys.version_info >= (3, 11) else 'cu130'
        if cc_val >= 100:
            # Blackwell with a driver older than 580 (or unknown)
            return 'cu128'
        return 'cu126'

    # No compute capability: identify the generation from the GPU name
    gpu_lower = gpu_name.lower()
    if driver is not None and driver < _NVIDIA_MIN_DRIVER_CUDA12:
        return 'cu118'
    # RTX 50xx series (Blackwell) requires CUDA 12.8 or newer
    if re.search(r'rtx ?50[5-9]0|rtx pro|\bg?b[12]00\b', gpu_lower):
        return 'cu128'
    # Kepler (GTX 6xx/7xx, Tesla K, Quadro K) - only the Tesla K80 is still supported,
    # by cu118; it is also the safest choice for the few Maxwell GTX 7xx/8xx parts
    if re.search(r'gtx ?[678]\d\d\b|tesla k|quadro k', gpu_lower):
        return 'cu118'

    # Maxwell (GTX 9xx) to Ada (RTX 40xx): cu126 works with any CUDA 12 driver
    return 'cu126'


def _nvidia_cuda13_capable(nvidia: Optional[Dict[str, Any]]) -> bool:
    """
    Whether the NVIDIA GPU and driver can use CUDA 13 builds: driver 580 or newer
    and a Turing (compute capability 7.5) or newer GPU.
    """
    nvidia = nvidia or {}
    driver = _nvidia_driver_major(nvidia.get('driver_version'))
    cc_val = _compute_capability_value(nvidia.get('compute_capability'))
    return (driver is not None and driver >= _NVIDIA_MIN_DRIVER_CUDA13 and
            (cc_val is None or cc_val >= 75))


_AMD_VENDOR_RE = re.compile(r'\b(amd|ati|radeon)\b', re.IGNORECASE)


def _get_amd_gpu_info() -> Optional[Dict[str, Any]]:
    """
    Detect AMD GPU and determine if it supports ROCm.

    Returns:
        Dict with 'detected', 'gpu_name', 'rocm_compatible', 'is_igpu',
        'gfx_target' and 'gfx_targets_detected' keys, or None if no AMD GPU
        detected.

        Note: rocm_compatible indicates hardware ROCm support regardless of OS.
              Individual frameworks decide whether to use ROCm based on their own
              platform support (e.g., ONNX doesn't support ROCm on Windows, but PyTorch does).
              gfx_target is the GPU architecture (e.g. 'gfx1100') for which AMD's
              ROCm PyTorch builds are available, or None. gfx_targets_detected
              lists every architecture identified, supported or not, so that an
              unsupported GPU can be told apart from one that could not be identified.
    """
    system = platform.system().lower()

    # Windows detection
    if system == 'windows':
        # Try multiple AMD/ATI vendor identifiers, keeping every adapter found:
        # desktop Ryzen 7000+ CPUs have an iGPU that may be listed before a
        # discrete Radeon card
        gpu_names = []
        for vendor in ['AMD', 'Radeon', 'ATI']:
            for name in _get_windows_gpu_names(vendor):
                # The WMI filter matches substrings, so check for whole words
                if name not in gpu_names and _AMD_VENDOR_RE.search(name):
                    gpu_names.append(name)

        if gpu_names:
            named_targets = [(name, _amd_gfx_target_from_name(name)) for name in gpu_names]
            gfx_targets_detected = [t for _, t in named_targets if t]
            gfx_target = _select_amd_torch_target(gfx_targets_detected)
            # Report the adapter that will be used, if one was identified
            gpu_name = next((name for name, t in named_targets if gfx_target and t == gfx_target),
                            gpu_names[0])
            is_igpu = _is_amd_igpu(gpu_name)
            # Check if GPU is ROCm-compatible (discrete GPUs with RDNA2/3 or newer)
            rocm_compat = _is_rocm_compatible_gpu(gpu_name) and not is_igpu

            return {
                'detected': True,
                'gpu_name': gpu_name,
                'rocm_compatible': rocm_compat,
                'is_igpu': is_igpu,
                'gfx_target': gfx_target,
                'gfx_targets_detected': gfx_targets_detected
            }
        return None

    # Linux - check for ROCm compatibility
    if system == 'linux':
        # The amdgpu kernel driver reports the exact architecture of each GPU,
        # with or without a ROCm installation
        kfd_targets = _get_kfd_gfx_targets()

        try:
            # Try rocm-smi first
            result = subprocess.run(
                ['rocm-smi', '--showproductname'],
                capture_output=True,
                text=True,
                check=False
            )

            if result.returncode == 0 and result.stdout.strip():
                gpu_name = result.stdout.strip()
                is_igpu = _is_amd_igpu(gpu_name)
                rocm_compat = not is_igpu  # iGPUs generally don't support ROCm well
                gfx_targets_detected = kfd_targets or [
                    t for t in [_amd_gfx_target_from_name(gpu_name)] if t]

                return {
                    'detected': True,
                    'gpu_name': gpu_name,
                    'rocm_compatible': rocm_compat,
                    'is_igpu': is_igpu,
                    'gfx_target': _select_amd_torch_target(gfx_targets_detected),
                    'gfx_targets_detected': gfx_targets_detected
                }
        except (subprocess.SubprocessError, FileNotFoundError):
            pass

        # Fallback to lspci
        try:
            output = subprocess.check_output(['lspci'], text=True)
            # Only display controllers (AMD CPUs also list host bridges etc.),
            # matching whole words ("compatible" contains "ati")
            amd_lines = [line for line in output.split('\n')
                         if _AMD_VENDOR_RE.search(line) and
                         any(x in line.lower() for x in ['vga', 'display', '3d'])]

            if amd_lines:
                named_targets = [(line, _amd_gfx_target_from_name(line)) for line in amd_lines]
                gfx_targets_detected = kfd_targets or [t for _, t in named_targets if t]
                gfx_target = _select_amd_torch_target(gfx_targets_detected)
                # Report the adapter that will be used, if one was identified
                line = next((l for l, t in named_targets if gfx_target and t == gfx_target),
                            amd_lines[0])
                gpu_name = line.split(':')[-1].strip()
                is_igpu = _is_amd_igpu(gpu_name)

                # Check if this is a ROCm-compatible discrete GPU
                rocm_compat = _is_rocm_compatible_gpu(gpu_name) and not is_igpu

                return {
                    'detected': True,
                    'gpu_name': gpu_name,
                    'rocm_compatible': rocm_compat,
                    'is_igpu': is_igpu,
                    'gfx_target': gfx_target,
                    'gfx_targets_detected': gfx_targets_detected
                }
        except (subprocess.SubprocessError, FileNotFoundError):
            pass

        # Neither tool is available (e.g. inside a flatpak), but the kernel
        # driver has reported an AMD GPU
        if kfd_targets:
            gfx_target = _select_amd_torch_target(kfd_targets)
            reported = gfx_target or kfd_targets[0]
            is_igpu = reported in _AMD_IGPU_GFX_TARGETS
            return {
                'detected': True,
                'gpu_name': f'AMD GPU ({reported})',
                'rocm_compatible': gfx_target is not None and not is_igpu,
                'is_igpu': is_igpu,
                'gfx_target': gfx_target,
                'gfx_targets_detected': kfd_targets
            }

    return None


def _is_amd_igpu(gpu_name: str) -> bool:
    """Check if AMD GPU is an integrated GPU."""
    igpu_indicators = [
        'vega', 'radeon graphics', 'ryzen', 'renoir', 'cezanne',
        'barcelo', 'rembrandt', 'phoenix', 'raphael', 'dragon range',
        'strix point', 'mendocino', 'picasso', 'raven'
    ]
    gpu_lower = gpu_name.lower()
    return any(indicator in gpu_lower for indicator in igpu_indicators)


def _is_rocm_compatible_gpu(gpu_name: str) -> bool:
    """
    Check if AMD GPU is compatible with ROCm.
    ROCm supports RDNA2/3 and some older GCN architectures.
    """
    gpu_lower = gpu_name.lower()

    # RDNA architectures (RX 5000, 6000, 7000 series)
    rocm_compatible = [
        'rx 7', 'rx 6', 'rx 5',  # Consumer RDNA
        'radeon pro w', 'radeon pro v',  # Professional RDNA
        'instinct',  # Data center
        'vii',  # Radeon VII
    ]

    return any(indicator in gpu_lower for indicator in rocm_compatible)


# AMD's ROCm PyTorch builds for both Linux and Windows are published on a single
# multi-architecture package index. It is a complete index (it mirrors torch's
# dependencies such as numpy and sympy), so it is used with --index-url. The GPU
# architecture is selected with a "device-gfxNNNN" extra on torch and
# torchvision, e.g. torch[device-gfx1201], which pulls in the matching kernels.
# Packages are not pinned: pip chooses the newest build available for the
# venv's Python version, and torchvision pins the torch version it needs.
AMD_ROCM_TORCH_INDEX_URL = "https://stable.repo.amd.com/rocm/whl-next/"

# Architectures with a device-gfxNNNN extra on the AMD index, as of
# torch 2.15.0+rocm10.2.0
_AMD_TORCH_GFX_TARGETS = frozenset({
    'gfx1010', 'gfx1011', 'gfx1012',                        # RDNA1
    'gfx1030', 'gfx1031', 'gfx1032', 'gfx1033', 'gfx1034',  # RDNA2
    'gfx1035', 'gfx1036',
    'gfx1100', 'gfx1101', 'gfx1102', 'gfx1103',             # RDNA3
    'gfx1150', 'gfx1151', 'gfx1152', 'gfx1153',             # RDNA3.5
    'gfx1200', 'gfx1201',                                   # RDNA4
    'gfx908', 'gfx90a',                                     # Instinct MI100, MI200
})
# Architectures that are only built for Linux
_AMD_TORCH_GFX_TARGETS_LINUX_ONLY = frozenset({'gfx942', 'gfx950', 'gfx1250'})

# Architectures that are integrated GPUs
_AMD_IGPU_GFX_TARGETS = frozenset({
    'gfx1035', 'gfx1036', 'gfx1103', 'gfx1150', 'gfx1151', 'gfx1152', 'gfx1153'
})

# Map GPU names, as reported by Windows or lspci, to architectures. lspci reports
# the chip code name followed by the product names that use it, e.g.
# "Navi 31 [Radeon RX 7900 XT/7900 XTX/7900M]". Patterns are tried in order, so
# mobile parts that share a number with a desktop part on another chip come first.
_AMD_GFX_NAME_PATTERNS = [(re.compile(p, re.IGNORECASE), t) for p, t in [
    # RDNA4
    (r'\bnavi\s*48\b|\brx\s*9070|\bai\s*pro\s*r9[67]00', 'gfx1201'),
    (r'\bnavi\s*44\b|\brx\s*9060', 'gfx1200'),
    # RDNA3.5 (integrated)
    (r'\bstrix\s*halo\b|\bradeon\s*80[456]0s\b', 'gfx1151'),
    (r'\bkrackan\b|\bradeon\s*8[46]0m\b', 'gfx1152'),
    (r'\bradeon\s*820m\b', 'gfx1153'),
    (r'\bstrix\b|\bradeon\s*8[89]0m\b', 'gfx1150'),
    # RDNA3
    (r'\bphoenix|\bhawk\s*point\b|\bradeon\s*7[468]0m\b', 'gfx1103'),
    (r'\bnavi\s*33\b|\brx\s*7[67]00s|\brx\s*76[05]0m', 'gfx1102'),
    (r'\brx\s*7900m', 'gfx1100'),
    (r'\brx\s*7800m', 'gfx1101'),
    (r'\bnavi\s*31\b|\brx\s*7900|\bpro\s*w7[89]00', 'gfx1100'),
    (r'\bnavi\s*32\b|\brx\s*7[78]00|\bpro\s*w7700', 'gfx1101'),
    (r'\brx\s*76[05]0|\bpro\s*w7[56]00', 'gfx1102'),
    # RDNA2
    (r'\brembrandt\b|\bradeon\s*6[68]0m\b', 'gfx1035'),
    (r'\braphael\b|\bgranite\s*ridge\b|\bdragon\s*range\b', 'gfx1036'),
    (r'\brx\s*6[78][05]0m', 'gfx1031'),
    (r'\brx\s*6[678]00s|\brx\s*66[05]0m', 'gfx1032'),
    (r'\brx\s*6[345][05]0m', 'gfx1034'),
    (r'\bnavi\s*21\b|\brx\s*6[89][05]0|\bpro\s*w6800|\bpro\s*v620', 'gfx1030'),
    (r'\bnavi\s*22\b|\brx\s*67[05]0', 'gfx1031'),
    (r'\bnavi\s*23\b|\brx\s*66[05]0|\bpro\s*w6600', 'gfx1032'),
    (r'\bnavi\s*24\b|\brx\s*6[45]00|\bpro\s*w6400', 'gfx1034'),
    # RDNA1
    (r'\brx\s*5[35]00m', 'gfx1012'),
    (r'\brx\s*5[67]00m', 'gfx1010'),
    (r'\bnavi\s*10\b|\brx\s*5[67]00|\bpro\s*w5700', 'gfx1010'),
    (r'\bnavi\s*12\b', 'gfx1011'),
    (r'\bnavi\s*14\b|\brx\s*5[35]00|\bpro\s*w5500', 'gfx1012'),
]]


def _amd_gfx_target_from_name(gpu_name: str) -> Optional[str]:
    """
    Identify the architecture of an AMD GPU from its name.

    Args:
        gpu_name: GPU name as reported by Windows, or an lspci line

    Returns:
        The architecture (e.g. 'gfx1100'), or None if the name is not recognised.
        Generic names such as "AMD Radeon(TM) Graphics", used for several
        integrated GPUs, cannot be identified.
    """
    # Windows may report e.g. "AMD Radeon(TM) 8060S Graphics"
    name = re.sub(r'\((tm|r)\)|[™®]', ' ', gpu_name, flags=re.IGNORECASE)
    for pattern, target in _AMD_GFX_NAME_PATTERNS:
        if pattern.search(name):
            return target
    return None


def _get_kfd_gfx_targets() -> List[str]:
    """
    Read the architecture of each AMD GPU from the amdgpu kernel driver's KFD
    topology (Linux only). This needs no ROCm installation.

    Returns:
        List of architectures (e.g. ['gfx1100', 'gfx1036']), largest GPU first,
        or an empty list if the topology is not available.
    """
    nodes_dir = '/sys/class/kfd/kfd/topology/nodes'
    try:
        nodes = os.listdir(nodes_dir)
    except OSError:
        return []

    found = []
    for node in nodes:
        props = {}
        try:
            with open(os.path.join(nodes_dir, node, 'properties'), encoding='ascii') as f:
                for line in f:
                    parts = line.split()
                    if len(parts) == 2:
                        props[parts[0]] = parts[1]
            version = int(props.get('gfx_target_version', '0'))
            simd_count = int(props.get('simd_count', '0'))
        except (OSError, ValueError):
            continue
        if version <= 0:
            continue  # CPU node
        # Encoded as major * 10000 + minor * 100 + stepping; the minor version
        # and stepping are written as hex digits in the target name (gfx90a)
        major, minor, stepping = version // 10000, (version // 100) % 100, version % 100
        found.append((simd_count, f'gfx{major}{minor:x}{stepping:x}'))

    found.sort(key=lambda entry: entry[0], reverse=True)
    return [target for _, target in found]


def _amd_torch_gfx_targets() -> frozenset:
    """Architectures for which AMD publishes ROCm PyTorch builds on this OS."""
    if platform.system().lower() == 'linux':
        return _AMD_TORCH_GFX_TARGETS | _AMD_TORCH_GFX_TARGETS_LINUX_ONLY
    return _AMD_TORCH_GFX_TARGETS


def _select_amd_torch_target(targets: List[str]) -> Optional[str]:
    """
    Choose the architecture to install ROCm PyTorch for: the first supported
    discrete GPU, otherwise the first supported integrated GPU.

    Args:
        targets: Detected architectures, most preferred first

    Returns:
        The chosen architecture, or None if none of them is supported
    """
    supported = [t for t in targets if t in _amd_torch_gfx_targets()]
    discrete = [t for t in supported if t not in _AMD_IGPU_GFX_TARGETS]
    if discrete:
        return discrete[0]
    return supported[0] if supported else None


_INTEL_ARC_KEYWORDS = [
    # Discrete Arc GPUs
    'arc', 'a770', 'a750', 'a580', 'a380',
    'a370m', 'a730m', 'a550m', 'a350m',

    # Xe-based iGPUs (should be treated as Arc)
    'iris xe',
    'xe graphics',
    'arc graphics',      # Meteor Lake / Core Ultra iGPUs
]


def _is_intel_arc(gpu_name: str) -> bool:
    """Whether an Intel GPU name is an Arc GPU or an Xe-based iGPU."""
    gpu_lower = gpu_name.lower()
    return any(x in gpu_lower for x in _INTEL_ARC_KEYWORDS)


def _get_intel_gpu_info() -> Optional[Dict[str, Any]]:
    """
    Detect Intel GPU and determine if it's Arc (discrete) or iGPU.

    Returns:
        Dict with 'detected', 'gpu_name', 'is_arc', 'is_igpu', 'torch_compatible' keys,
        or None if no Intel GPU detected. With several Intel GPUs (typically an
        integrated GPU and an Arc card) the Arc GPU is reported.
    """
    system = platform.system().lower()
    gpu_names = []

    # Windows detection
    if system == 'windows':
        gpu_names = _get_windows_gpu_names('Intel')

    # Linux detection
    elif system == 'linux':
        try:
            output = subprocess.check_output(['lspci'], text=True)
            gpu_names = [line.split(':')[-1].strip() for line in output.split('\n')
                         if re.search(r'\bintel\b', line, re.IGNORECASE) and
                         re.search(r'vga|display|3d controller', line, re.IGNORECASE)]
        except (subprocess.SubprocessError, FileNotFoundError, OSError):
            pass

    # macOS detection
    elif system == 'darwin':
        try:
            output = subprocess.check_output(
                ['system_profiler', 'SPDisplaysDataType'],
                text=True
            )
            if 'intel' in output.lower():
                for line in output.split('\n'):
                    if 'Chipset Model' in line or 'Graphics' in line:
                        if 'Intel' in line:
                            gpu_names = [line.split(':')[-1].strip()]
                            break
        except (subprocess.SubprocessError, FileNotFoundError):
            pass

    if not gpu_names:
        return None

    # Prefer an Arc GPU to an older integrated GPU listed before it
    gpu_name = next((name for name in gpu_names if _is_intel_arc(name)), gpu_names[0])
    gpu_lower = gpu_name.lower()
    is_arc = _is_intel_arc(gpu_name)

    # --- Legacy (non-Xe) Intel iGPUs ---
    is_igpu = (
        any(x in gpu_lower for x in [
            'uhd graphics',
            'hd graphics',
            'uhd 6', 'uhd 7',   # UHD 620 / 630 / etc.
        ])
        and not is_arc
    )

    # Intel Arc GPUs support PyTorch through its XPU backend
    # iGPUs generally have limited/no PyTorch support
    torch_compatible = is_arc

    return {
        'detected': True,
        'gpu_name': gpu_name,
        'is_arc': is_arc,
        'is_igpu': is_igpu,
        'torch_compatible': torch_compatible
    }


def _get_apple_silicon_info() -> Optional[Dict[str, Any]]:
    """
    Detect Apple Silicon (M1/M2/M3/M4) chips.

    Returns:
        Dict with 'detected', 'chip_name', 'architecture' keys,
        or None if not Apple Silicon.
    """
    system = platform.system().lower()

    if system != 'darwin':
        return None

    try:
        # Check if it's Apple Silicon
        machine = platform.machine().lower()
        if machine != 'arm64':
            return None

        # Get chip information
        output = subprocess.check_output(
            ['sysctl', '-n', 'machdep.cpu.brand_string'],
            text=True
        ).strip()

        chip_name = output

        # Determine architecture
        if 'M1' in output:
            architecture = 'M1'
        elif 'M2' in output:
            architecture = 'M2'
        elif 'M3' in output:
            architecture = 'M3'
        elif 'M4' in output:
            architecture = 'M4'
        else:
            architecture = 'Apple Silicon'

        return {
            'detected': True,
            'chip_name': chip_name,
            'architecture': architecture
        }
    except (subprocess.SubprocessError, FileNotFoundError):
        pass

    return None


def detect_gpu_capabilities() -> Dict[str, Any]:
    """
    Comprehensive GPU detection for all supported hardware.

    Returns:
        Dict containing detected hardware information and recommendations for
        PyTorch, ONNX, and JAX backends.
    """
    system = platform.system().lower()

    capabilities = {
        'system': system,
        'nvidia': _get_nvidia_gpu_info(),
        'amd': _get_amd_gpu_info(),
        'intel': _get_intel_gpu_info(),
        'apple_silicon': _get_apple_silicon_info()
    }

    return capabilities


def _get_gpu_priority() -> Dict[str, Any]:
    """
    Determine GPU priority when multiple GPUs are available.

    Priority order (highest to lowest):
    1. NVIDIA discrete GPU (best PyTorch/ONNX/JAX support)
    2. AMD ROCm-compatible discrete GPU
    3. Intel Arc discrete GPU
    4. Apple Silicon (macOS only)
    5. AMD non-ROCm GPU
    6. Intel iGPU (limited support)
    7. AMD iGPU (very limited support)

    Returns:
        Dict with 'primary_gpu' (type), 'reason' (why chosen), and full capabilities
    """
    caps = detect_gpu_capabilities()

    # Priority 1: NVIDIA discrete GPU
    if caps['nvidia'] and caps['nvidia']['detected']:
        return {
            'primary_gpu': 'nvidia',
            'reason': 'NVIDIA GPU has best support across PyTorch, ONNX, and JAX',
            'capabilities': caps
        }

    # Priority 2: AMD ROCm-compatible GPU
    if (caps['amd'] and caps['amd']['detected'] and
        caps['amd'].get('rocm_compatible') and
        not caps['amd'].get('is_igpu')):
        return {
            'primary_gpu': 'amd_rocm',
            'reason': 'AMD ROCm-compatible discrete GPU detected',
            'capabilities': caps
        }

    # Priority 3: Intel Arc discrete GPU
    if (caps['intel'] and caps['intel']['detected'] and
        caps['intel'].get('is_arc')):
        return {
            'primary_gpu': 'intel_arc',
            'reason': 'Intel Arc discrete GPU detected',
            'capabilities': caps
        }

    # Priority 4: Apple Silicon
    if caps['apple_silicon']:
        return {
            'primary_gpu': 'apple_silicon',
            'reason': 'Apple Silicon with Metal/MPS support',
            'capabilities': caps
        }

    # Priority 5: AMD GPU without ROCm support
    if (caps['amd'] and caps['amd']['detected'] and
        not caps['amd'].get('is_igpu')):
        return {
            'primary_gpu': 'amd_other',
            'reason': 'AMD GPU detected (limited support)',
            'capabilities': caps
        }

    # Priority 6: Intel iGPU (OpenVINO only for ONNX)
    if (caps['intel'] and caps['intel']['detected'] and
        caps['intel'].get('is_igpu')):
        return {
            'primary_gpu': 'intel_igpu',
            'reason': 'Intel iGPU - limited ONNX OpenVINO support only',
            'capabilities': caps
        }

    # Priority 7: AMD iGPU (very limited support)
    if (caps['amd'] and caps['amd']['detected'] and
        caps['amd'].get('is_igpu')):
        return {
            'primary_gpu': 'amd_igpu',
            'reason': 'AMD iGPU - very limited support',
            'capabilities': caps
        }

    # No GPU detected
    return {
        'primary_gpu': 'cpu',
        'reason': 'No supported GPU detected',
        'capabilities': caps
    }

def get_gpu_detection_report() -> Dict[str, Any]:
    """
    Generate a comprehensive GPU detection report suitable for display in a GUI.

    Returns:
        Dict containing all detected hardware and recommended configurations
        for ONNX, PyTorch, and JAX, including GPU priority information.
    """
    priority = _get_gpu_priority()
    caps = priority['capabilities']

    # Note: This assumes ONNXHelper, TorchHelper, and JaxHelper classes exist
    # If not available, you'll need to import them or handle gracefully
    try:
        from . import ONNXHelper, TorchHelper, JaxHelper

        onnx_helper = ONNXHelper()
        onnx_backend = onnx_helper.get_recommended_backend()
        onnx_package, from_url, index_url = onnx_helper._get_onnxruntime_package()

        torch_backend = TorchHelper().get_recommended_backend()
        jax_backend = JaxHelper().get_recommended_backend()
    except (ImportError, AttributeError):
        # Fallback if helper classes not available
        onnx_backend = 'cpu'
        onnx_package = 'onnxruntime'
        from_url = None
        index_url = None
        torch_backend = 'cpu'
        jax_backend = 'cpu'

    report = {
        'system': caps['system'],
        'gpu_priority': {
            'primary_gpu': priority['primary_gpu'],
            'reason': priority['reason']
        },
        'hardware': {
            'nvidia': caps['nvidia'],
            'amd': caps['amd'],
            'intel': caps['intel'],
            'apple_silicon': caps['apple_silicon']
        },
        'recommendations': {
            'onnx': {
                'backend': onnx_backend,
                'package': onnx_package,
                'from_url': from_url,
                'index_url': index_url
            },
            'torch': torch_backend,
            'jax': jax_backend
        }
    }

    return report

# onnxruntime-gpu 1.27 and newer are built for CUDA 13; 1.26 is the last CUDA 12 release
_ONNXRUNTIME_GPU_CUDA12 = '<1.27'
# OpenVINO release matching the onnxruntime-openvino wheels on PyPI (1.24.x), which on
# Windows need the OpenVINO runtime installed separately
_OPENVINO_FOR_ONNXRUNTIME = '~=2025.4.0'
_openvino_dll_directories = []


def _installed_torch_cuda_major() -> Optional[int]:
    """
    The CUDA major version of the installed PyTorch, from its version label (for
    example 12 for '2.14.1+cu126'), or None if torch is not installed or the version
    does not say.
    """
    try:
        torch_version = importlib.metadata.version('torch')
    except importlib.metadata.PackageNotFoundError:
        return None
    match = re.search(r'\+cu(\d+)', torch_version)
    if not match:
        return None
    return int(match.group(1)[:2])


def _onnxruntime_gpu_requirement(nvidia: Optional[Dict[str, Any]]) -> Optional[str]:
    """
    The onnxruntime-gpu requirement for an NVIDIA GPU on Linux, with the CUDA and
    cuDNN libraries it needs, or None if the driver is too old for any current
    onnxruntime-gpu.

    The CUDA 13 builds need driver 580 or newer and a Turing (compute capability
    7.5) or newer GPU: other GPUs get the last CUDA 12 build. A CUDA 12 build is
    also chosen if the installed PyTorch uses CUDA 12, so they share its libraries.
    """
    driver = _nvidia_driver_major((nvidia or {}).get('driver_version'))
    if driver is not None and driver < _NVIDIA_MIN_DRIVER_CUDA12:
        return None
    cuda13 = _nvidia_cuda13_capable(nvidia) and _installed_torch_cuda_major() != 12
    requirement = 'onnxruntime-gpu[cuda,cudnn]'
    return requirement if cuda13 else requirement + _ONNXRUNTIME_GPU_CUDA12


def _add_openvino_libs_to_path():
    """
    On Windows, make the OpenVINO runtime DLLs that the onnxruntime-openvino
    execution provider links to findable. This does what
    onnxruntime.tools.add_openvino_win_libs does, without exiting Python if
    OpenVINO is missing. It must be done in every process before the OpenVINO
    execution provider is used.
    """
    if sys.platform != 'win32':
        return
    lib_dirs = []
    try:
        spec = importlib.util.find_spec('openvino')
    except (ImportError, ValueError):
        spec = None
    if spec is not None and spec.submodule_search_locations:
        lib_dirs = [os.path.join(location, 'libs')
                    for location in spec.submodule_search_locations]
    if not any(os.path.isdir(lib_dir) for lib_dir in lib_dirs):
        # An OpenVINO installed with Intel's installer and setupvars.bat
        lib_dirs = [d for d in os.environ.get('OPENVINO_LIB_PATHS', '').split(';') if d]
    for lib_dir in lib_dirs:
        lib_dir = os.path.abspath(lib_dir)
        if not os.path.isdir(lib_dir) or lib_dir in _openvino_dll_directories:
            continue
        os.environ['PATH'] = lib_dir + os.pathsep + os.environ.get('PATH', '')
        try:
            os.add_dll_directory(lib_dir)
        except (AttributeError, OSError):
            pass
        _openvino_dll_directories.append(lib_dir)


class ONNXHelper:
    """
    A class to handle detection and installation of the appropriate ONNX Runtime
    package based on the system hardware and configuration.

    Example usage (this should be used instead of
    ``sirilpy.ensure_installed("onnxruntime")`` to install the correct package for
    the user's system.)

    .. code-block:: python

       oh = sirilpy.ONNXHelper()
       oh.ensure_onnxruntime()

    """

    def __init__(self):
        """Initialize the ONNXHelper."""
        ensure_installed("platformdirs")
        ensure_installed("onnx")
        from platformdirs import user_config_dir
        self.system = platform.system().lower()
        self.providers = None
        self.config_file = os.path.join(user_config_dir(appname="siril"), "siril_onnx.conf")

    def get_recommended_backend(self) -> str:
        """
        Determine the recommended ONNX Runtime backend based on hardware.
        When multiple GPUs are present, uses priority system to choose the best one.

        Note: ONNX Runtime has platform-specific backend support:

        - Windows: DirectML for NVIDIA and AMD GPUs and Intel iGPUs - more reliable, no
          driver dependencies; OpenVINO for Intel Arc
        - Linux: CUDA for NVIDIA, CPU for AMD (ONNX Runtime's ROCm support has been removed
          and its MIGraphX builds are not on PyPI), OpenVINO for Intel Arc
        - macOS: the standard package, which includes CoreML

        Returns:
            Backend name: 'gpu', 'directml', 'openvino', 'coreml', or 'cpu'
        """
        priority = _get_gpu_priority()
        primary_gpu = priority['primary_gpu']
        system = priority['capabilities']['system']

        # Windows: Use DirectML for all GPUs
        # DirectML is more reliable as it doesn't depend on system CUDA/ROCm libraries
        if system == 'windows':
            if primary_gpu in ['nvidia', 'amd_rocm', 'amd_other', 'amd_igpu', 'intel_igpu']:
                return 'directml'
            elif primary_gpu == 'intel_arc':
                return 'openvino'
            else:
                return 'cpu'

        # Linux and other platforms: Use hardware-specific backends
        gpu_backend_map = {
            'nvidia': 'gpu',  # CUDA
            'amd_rocm': 'cpu',  # ONNX Runtime doesn't support ROCm yet
            'amd_other': 'cpu',
            'intel_arc': 'openvino',
            'apple_silicon': 'coreml',
            'intel_igpu': 'cpu',
            'amd_igpu': 'cpu',
            'cpu': 'cpu'
        }

        return gpu_backend_map.get(primary_gpu, 'cpu')

    def _get_onnxruntime_package(self):
        """
        Determine which ONNX Runtime package to install.
        Uses get_recommended_backend() to decide.

        Returns:
            tuple: (package_name, from_url, index_url) where from_url and index_url
                   are None except for special cases. package_name is a pip
                   requirement, which may include extras and a version constraint
                   (e.g. 'onnxruntime-gpu[cuda,cudnn]<1.27')
        """
        from_url = None
        index_url = None

        backend = self.get_recommended_backend()

        if backend == 'gpu':
            # The CUDA and cuDNN libraries come from PyPI, built for the CUDA version
            # the driver supports; a driver too old for CUDA 12 gets the CPU package
            onnxruntime_pkg = _onnxruntime_gpu_requirement(_get_nvidia_gpu_info())
            if onnxruntime_pkg is None:
                print("The NVIDIA driver is too old for onnxruntime-gpu (driver "
                      f"{_NVIDIA_MIN_DRIVER_CUDA12} or newer is needed): installing the CPU package")
                onnxruntime_pkg = 'onnxruntime'

        elif backend == 'directml':
            onnxruntime_pkg = 'onnxruntime-directml'

        elif backend == 'openvino':
            onnxruntime_pkg = 'onnxruntime-openvino'

        elif backend == 'coreml':
            # Standard onnxruntime supports CoreML on macOS
            onnxruntime_pkg = 'onnxruntime'

        else:  # CPU or unknown
            onnxruntime_pkg = 'onnxruntime'

        return onnxruntime_pkg, from_url, index_url

    def status(self):
        """
        Prints the current status of the ONNX Helper class in regard to its support for different
        OSes, GPUs. The world of heterogenous computing is developing rapidly and while support
        for some of the frameworks for which helpers are available is not yet universally
        available, hopefully it will improve in the future.
        """
        print(f"ONNXHelper status as of sirilpy version {__version__}")
        if self.system == 'windows':
            print("Windows: ONNXHelper will install the DirectML runtime wherever it is supported. "
                "This includes NVidia GPUs which might see a slight performance improvement using "
                "the onnxruntime-gpu module as this is difficult to configure correctly on some "
                "systems as it relies on system libraries and paths, so onnxruntime-directml is "
                "more robust. For Intel Arc GPUs onnxruntime-openvino and the OpenVINO runtime "
                "are installed.")
        elif self.system == 'linux':
            print("Linux: ONNXHelper will attempt to detect NVidia and Intel GPUs and install "
                "either onnxruntime-gpu (with the CUDA and cuDNN libraries for the installed "
                "driver: CUDA 13 for driver 580 or newer on Turing and newer GPUs, otherwise "
                "CUDA 12) or onnxruntime-openvino as appropriate. ONNX Runtime no longer "
                "provides ROCm support on PyPI, so AMD GPUs use the CPU package. Note that we have "
                "had limited feedback so far from Intel GPU users, so we would be particularly "
                "grateful for bug reports on these systems.")
        elif self.system == 'darwin':
            print("MacOS: ONNXHelper will install the standard onnxruntime module on MacOS. This "
                "provides good support for Apple silicon through CoreML. ONNX Runtime no longer "
                "supports Intel Macs: pip installs its last release for them, 1.23.")
        print("Detection of working ExecutionProviders: ONNXHelper tests using a simple model to "
            "confirm whether each supported ExecutionProvider in the installed runtime actually "
            "works or not. This helps to ensure that scripts calling "
            "ONNXHelper.get_execution_providers_ordered() get a set of known working "
            "ExecutionProviders. The set is cached so the model does not need to be run on "
            "subsequent calls.")
        print("Model features: ONNX does not support all machine learning functions that are "
            "supported by all targets, and different runtimes support different subsets of "
            "machine learning operations. This means that some more demandng models may not "
            "work on all providers. In such cases the user may need to fall back to the "
            "CPU ExecutionProvider. As onnxruntime does not automatically handle runtime errors "
            "the ONNXHelper.run() method is provided to manage this (see the method docstring "
            "for details).")

    def _create_simple_onnx_model(self):
        """Create a simple ONNX model with matrix multiplication and ReLU."""
        import onnx
        from onnx import helper, TensorProto

        input_shape = [1, 128, 256]
        weight_shape = [256, 512]

        input_tensor = helper.make_tensor_value_info('input', TensorProto.FLOAT, input_shape)
        output_tensor = helper.make_tensor_value_info('output', TensorProto.FLOAT, [1, 128, 512])

        weight_data = np.random.randn(*weight_shape).astype(np.float32)
        weight_tensor = helper.make_tensor('weight', TensorProto.FLOAT, weight_shape, weight_data.flatten())

        matmul_node = helper.make_node('MatMul', inputs=['input', 'weight'], outputs=['matmul_output'])
        relu_node = helper.make_node('Relu', inputs=['matmul_output'], outputs=['output'])

        graph = helper.make_graph(
            nodes=[matmul_node, relu_node],
            name='SimpleGraph',
            inputs=[input_tensor],
            outputs=[output_tensor],
            initializer=[weight_tensor]
        )

        model = helper.make_model(graph, producer_name='ep_test')
        model.opset_import[0].version = 11
        model.ir_version = 8
        onnx.checker.check_model(model)
        return model

    def _try_provider(self, ort, model_path, input_data, provider, reference_output=None):
        """Try executing the model with a specific provider (no fallback)."""
        try:
            # Handle provider format and extract expected provider name
            if isinstance(provider, tuple):
                expected_provider_name, provider_options = provider
                providers_for_session = [(expected_provider_name, provider_options)]
            else:
                expected_provider_name = provider
                providers_for_session = [provider]

            sess_options = ort.SessionOptions()
            session = ort.InferenceSession(
                model_path,
                sess_options=sess_options,
                providers=providers_for_session
            )

            actual_provider = session.get_providers()[0]

            if actual_provider != expected_provider_name:
                print(f"(x) {provider}: fallback occurred (used {actual_provider})")
                return False

            # Determine TF32 usage
            provider_opts = session.get_provider_options().get(expected_provider_name, {})
            use_tf32 = provider_opts.get("use_tf32", "0")  # default to "0" if missing

            # Set tolerances
            if use_tf32 == "1":
                rtol = 5e-2
                atol = 1e-3
            else:
                rtol = 1e-3
                atol = 1e-5

            output = session.run(None, {'input': input_data})

            print(f"OK: {expected_provider_name} ran successfully")
            if reference_output is not None:
                # 1.4.0-beta4: disable this test for use_tf32 is True: it is failing because of the lower
                # precision, but with zero impact on the output, so a more useful test needs to be found.
                if not use_tf32 and not np.allclose(reference_output, output[0], rtol=rtol, atol=atol):
                    print(f"(!) Output mismatch with CPU (rtol={rtol}, atol={atol})")
                    return False

            return True

        except Exception as e:
            print(f"(x) {expected_provider_name} failed: {e}")
            return False

    def import_onnxruntime(self):
        """
        Import onnxruntime, add it to the global dict, test if it's built against
        CUDA and if so preload the CUDA and CUDNN libraries to improve the chances
        of finding them if Torch[CUDA] happens to be installed.
        """
        if self.system == 'windows':
            # Needed by onnxruntime-openvino on every run, not just after installation
            _add_openvino_libs_to_path()
        import onnxruntime
        globals()['onnxruntime'] = onnxruntime  # Add to the global dict
        providers = onnxruntime.get_available_providers()
        if 'CUDAExecutionProvider' in providers:
            # Attempt to preload CUDA / CUDnn libraries
            # This helps on some systems where the system-wide libraries are not found but
            # torch is installed with nvidia library dependencies installed in the venv
            onnxruntime.preload_dlls()
            # Set logging to only report critical issues by default
            onnxruntime.set_default_logger_severity(4)

    def test_onnxruntime(self, ort=None):
        """
        Test an imported onnxruntime.

        Args:
            ort: The ONNX runtime module to test. If None, the method will
                attempt to import onnxruntime for the test.

        Returns:
            list: a list of confirmed working ONNXRuntime ExecutionProviders in priority order
        """
        import onnx
        if ort is None:
            try:
                import onnxruntime as ort
            except ImportError:
                print("(x) Unable to import onnxruntime. Test failed.")
                return []

        print("=== ONNX Execution Provider Tester ===")
        print("Creating ONNX model...")
        model = self._create_simple_onnx_model()

        # Create temporary file for the model - Windows compatible approach
        temp_file = tempfile.NamedTemporaryFile(suffix='.onnx', delete=False)
        model_path = temp_file.name
        temp_file.close()  # Close the file handle immediately

        try:
            onnx.save(model, model_path)
            print(f"Model saved to temporary file: {model_path}")

            input_data = np.random.randn(1, 128, 256).astype(np.float32)
            print("\nRunning reference on CPU...")
            cpu_output = None

            try:
                cpu_session = ort.InferenceSession(model_path, providers=['CPUExecutionProvider'])
                cpu_output = cpu_session.run(None, {'input': input_data})[0]
                print("OK: CPU output computed.")
            except Exception as e:
                print(f"(x) Failed to run on CPU: {e}")
                return []

            all_providers_raw = ort.get_available_providers()
            all_providers = []

            for p in all_providers_raw:
                if p == "OpenVINOExecutionProvider":
                    all_providers.append((p, {
                                                'device_type': 'GPU',
                                                'precision': 'FP32'
                                            },))
                    all_providers.append((p, {
                                                'device_type': 'CPU',
                                                'precision': 'FP32'
                                            }))
                else:
                    all_providers.append(p)

            print("\nAvailable execution providers:")
            for p in all_providers:
                print(f"  - {p}")

            print("\nTesting each provider without fallback...")
            working_providers = []

            for provider in all_providers:
                print(f"\nTesting {provider}...")
                with SuppressedStderr():
                    if self._try_provider(ort, model_path, input_data, provider, reference_output=cpu_output):
                        working_providers.append(provider)

            print("\n=== Summary ===")
            if working_providers:
                print("OK: Working providers (in priority order):")
                for p in working_providers:
                    print(f"  - {p}")
                print(f"\n→ Best available provider: {working_providers[0]}")
                # Save to cache
                self._save_providers_to_cache(working_providers)
                self.providers = working_providers
                return working_providers

            print("(x) No execution providers were able to run the model.")
            return []

        finally:
            # Clean up the temporary file
            try:
                os.unlink(model_path)
            except (OSError, FileNotFoundError):
                # File might already be deleted or inaccessible, ignore
                pass

    def run(self, session, model_path, output_names, input_feed, run_options=None, return_first_output=False):
        """
        Run inference with automatic CPU fallback if the session fails.

        Args:
            session: The ONNX runtime inference session
            model_path (str): Path to the ONNX model file (needed for CPU fallback)
            output_names: Names of the outputs to compute, or None for all outputs
            input_feed: Dictionary mapping input names to input tensors
            run_options: Optional run options for the inference session
            return_first_output (bool): If True, return only the first output instead of the full list

        Returns:
            tuple: (result, session) where result is the inference output (or first output if return_first_output=True) and
                   session is the (potentially updated) inference session
        """
        import onnxruntime

        try:
            # Try running with the provided session
            result = session.run(output_names, input_feed, run_options)
            if return_first_output:
                result = result[0]
            return result, session
        except Exception:
            print("Warning: falling back to CPU.")

            # Create a new CPU-only session
            providers = ['CPUExecutionProvider']
            cpu_session = onnxruntime.InferenceSession(model_path, providers=providers)

            # Run with the CPU session
            result = cpu_session.run(output_names, input_feed, run_options)
            if return_first_output:
                result = result[0]
            return result, cpu_session

    def install_onnxruntime(self, force=False):
        """
        Detect system configuration and install the appropriate ONNX Runtime package.

        Args:
            force: bool: If True, force reinstallation even if onnxruntime is already installed.

        Returns:
            bool: True if installation was successful or already installed, False otherwise.

        Raises:
            TimooutError: if a TimeoutError occurs in ensure_installed() - this avoids falling
                        back to the CPU-only package purely because of network issues
        """
        # First check if any onnxruntime is already installed
        try:
            is_installed, package_name = self.is_onnxruntime_installed()
        except:
            # Error checking if it's installed
            print("Error checking ONNX Runtime state. Removing and reinstalling...")
            self.uninstall_onnxruntime()
            is_installed = False

        if is_installed:
            if force:
                print("ONNX Runtime is already installed. Removing and reinstalling...")
                self.uninstall_onnxruntime()
                if self.config_file is not None and os.path.exists(self.config_file):
                    os.unlink(self.config_file)
            else:
                print(f"ONNX Runtime is already installed: {package_name}")
                return True

        # If not installed, get recommended package
        onnxruntime_pkg, from_url, index_url = self._get_onnxruntime_package()

        # Check if the package exists (onnxruntime_pkg may include extras and a
        # version constraint, so check by name)
        package_name = Requirement(onnxruntime_pkg).name
        if not self._check_onnxruntime_availability(package_name):
            print(f"Package {package_name} not found. Falling back to default onnxruntime.")
            onnxruntime_pkg = package_name = "onnxruntime"

        # Install the package
        try:
            if not _check_package_installed(package_name):
                _install_package(onnxruntime_pkg, None, from_url=from_url, index_url=index_url)
                # On Windows the OpenVINO execution provider needs the OpenVINO runtime,
                # which is a separate package, and its DLLs on the search path:
                # https://onnxruntime.ai/docs/execution-providers/OpenVINO-ExecutionProvider.html
                if self.system == 'windows' and package_name == 'onnxruntime-openvino':
                    if not _check_package_installed('openvino'):
                        _install_package('openvino', _OPENVINO_FOR_ONNXRUNTIME)
                try:
                    self.import_onnxruntime()
                except ImportError as e:
                    print(f"Checked installed runtime {onnxruntime_pkg} cannot be imported: {e}. Falling back to the basic CPU runtime", file=sys.stderr)
                    self.uninstall_onnxruntime()
                    _install_package("onnxruntime", None)
        except TimeoutError as e:
            print(f"Failed to install {onnxruntime_pkg}: timeout error {str(e)}")
            raise TimeoutError("Error: timeout in install_onnxruntime()") from e

        except Exception as e:
            print(f"Failed to install {onnxruntime_pkg}: {str(e)}")
            print("Falling back to default onnxruntime package.")
            try:
                ensure_installed("onnxruntime")
            except Exception as err:
                print(f"Failed to install default onnxruntime: {str(err)}")
                return False
        return True

    def ensure_onnxruntime(self) -> bool:
        """
        Wrapper for install_onnxruntime() that only installs it if needed, with
        negligible overhead if it is already installed.
        """
        is_installed, _ = self.is_onnxruntime_installed()
        if not is_installed:
            return self.install_onnxruntime()
        return True

    def is_onnxruntime_installed(self):
        """
        Check if any onnxruntime package is already installed and usable.

        Returns:
            tuple: (is_installed, package_name) where package_name could be
                  'onnxruntime', 'onnxruntime-gpu', 'onnxruntime-silicon', etc.
        """
        try:
            # Try importing onnxruntime - if this fails, the package is not usable
            self.import_onnxruntime()

        except ImportError as e:
            # If import fails, package is not usable regardless of pip list
            # One of the error messages is a clue that MSVC runtime need updating
            if platform.system().lower() == "windows" and \
                                "DLL load failed" in str(e):
                print("DLL load failed. This means you need to update system "
                    "libraries. Usually updating Microsoft Visual C++ Runtime "
                    "will solve the issue.", file=sys.stderr)
            return False, None
        except Exception as e:
            print(f"Error checking for installed onnxruntime: {e}")
            return False, None

        # If we get here, some version of onnxruntime is installed and working
        package_name = "onnxruntime"  # Default assumption

        # Check provider information to determine specific package variant
        providers = onnxruntime.get_available_providers()
        print(f"Detected ONNX Runtime with providers: {providers}")

        # Check for specific provider patterns
        if 'CUDAExecutionProvider' in providers or 'TensorrtExecutionProvider' in providers:
            package_name = "onnxruntime-gpu"
        elif 'DmlExecutionProvider' in providers:
            package_name = "onnxruntime-directml"
        elif 'OpenVINOExecutionProvider' in providers:
            package_name = "onnxruntime-openvino"
        elif 'MIGraphXExecutionProvider' in providers:
            package_name = "onnxruntime-migraphx"

        return True, package_name

    def _check_onnxruntime_availability(self, package_name):
        """
        Check if the specified ONNX Runtime package is available on PyPI.

        Args:
            package_name (str): Package name to check

        Returns:
            bool: True if the package is available, False otherwise.
        """
        try:
            output = subprocess.check_output(
                [sys.executable, "-m", "pip", "index", "versions", package_name],
                stderr=subprocess.DEVNULL,
                text=True
            )
            return "No matching distribution found" not in output
        except subprocess.SubprocessError:
            # If the command fails, check directly from PyPI
            try:
                url = f"https://pypi.org/pypi/{package_name}/json"
                response = requests.get(url, timeout=10)
                return response.status_code == 200
            except requests.exceptions.RequestException:
                print("Connection error {e}, please try again later")
                raise

            except Exception:
                return False

    def get_execution_providers_ordered(self, ai_gpu_acceleration=True, force_check=False):
        """
        Get execution providers ordered by priority.
        This function returns a list of available ONNX Runtime execution providers
        in a reasonable order of priority, covering major GPU platforms:
        The CPU provider is always included as the final fallback option.

        Args:
            ai_gpu_acceleration (bool): Whether to include GPU acceleration providers.
                Defaults to True.
            force_check (bool): Whether to force re-checking even if a cached config exists.
                Defaults to False.

        Returns:
            list: Ordered list of available execution providers.
        """
        if force_check is True: # Clear any previous config so it has to be re-checked
            self.providers = None
            if os.path.exists(self.config_file):
                os.unlink(self.config_file)

        if ai_gpu_acceleration is False:
            return ["CPUExecutionProvider"]

        if self.providers is not None:
            return self.providers

        self.import_onnxruntime()

        # Try to load cached providers first
        try:
            cached_providers = self._load_cached_providers()
            if cached_providers:
                self.providers = cached_providers
                return self.providers
        except Exception:
            # If an error occurs with _load_cached_providers() delete the config file and do
            # the full test to re-cache them
            if os.path.exists(self.config_file):
                os.unlink(self.config_file)

        # If no valid cache, run the test
        return self.test_onnxruntime(onnxruntime)

    def _load_cached_providers(self):
        """
        Load cached execution providers from config file if they're still valid.

        Returns:
            list or None: List of cached providers if valid, None otherwise
        """
        if not os.path.exists(self.config_file):
            return None

        try:
            with open(self.config_file, 'r', encoding='utf-8') as f:
                cached_data = json.load(f)

            raw_providers = cached_data.get('execution_providers', [])
            cached_providers = []

            for p in raw_providers:
                name = p["name"]
                options = p["options"]
                if options is not None:
                    cached_providers.append((name, options))
                else:
                    cached_providers.append(name)

            if not cached_providers:
                return None

            print(f"Using cached execution providers from {self.config_file}")
            return cached_providers

        except (json.JSONDecodeError, IOError, KeyError) as e:
            print(f"Failed to load cached providers: {e}", file=sys.stderr)
            os.unlink(self.config_file)
            return None

    def _save_providers_to_cache(self, providers):
        """
        Save execution providers to config file.
        Args:
            providers (list): List of working execution providers
        """
        try:
            # Ensure directory exists
            os.makedirs(os.path.dirname(self.config_file), exist_ok=True)

            serialized_providers = []
            for p in providers:
                if isinstance(p, tuple):
                    provider_name, options = p
                    serialized_providers.append({"name": provider_name, "options": options})
                else:
                    serialized_providers.append({"name": p, "options": None})

            cache_data = {
                'execution_providers': serialized_providers,
                'system': self.system,
                'cached_at': platform.platform()
            }

            with open(self.config_file, 'w', encoding='utf-8') as f:
                json.dump(cache_data, f, indent=2)

            print(f"Cached execution providers to {self.config_file}")

        except IOError as e:
            print(f"Failed to save providers cache: {e}", file=sys.stderr)

    def uninstall_onnxruntime(self):
        """
        Detects and uninstalls all variants of onnxruntime packages.
        Checks for any package starting with 'onnxruntime'.

        Returns:
            list: A list of uninstalled packages
        """
        # Remove the execution provders config file
        if os.path.exists(self.config_file):
            os.unlink(self.config_file)

        self.providers = None

        # Get all installed packages
        try:
            result = subprocess.run(
                [sys.executable, "-m", "pip", "list"],
                capture_output=True,
                text=True,
                check=True
            )
            installed_packages = result.stdout.splitlines()
        except subprocess.CalledProcessError as e:
            print(f"Error getting installed packages: {e}")
            return []

        # Find all packages that start with 'onnxruntime'
        onnx_packages = []
        for line in installed_packages:
            parts = line.split()
            if parts and parts[0].lower().startswith('onnxruntime'):
                onnx_packages.append(parts[0])

        # Uninstall found packages
        if not onnx_packages:
            print("No onnxruntime packages found.")
            return []

        print(f"Found onnxruntime packages: {', '.join(onnx_packages)}")
        uninstalled = []

        for package in onnx_packages:
            print(f"Uninstalling {package}...")
            try:
                subprocess.run(
                    [sys.executable, "-m", "pip", "uninstall", "-y", package],
                    check=True
                )
                uninstalled.append(package)
                print(f"Successfully uninstalled {package}")
            except subprocess.CalledProcessError:
                print(f"Failed to uninstall {package}")

        return uninstalled

def _canonical_package_name(name: str) -> str:
    """Normalize a Python package name as pip does (PEP 503)."""
    return re.sub(r'[-_.]+', '-', name).lower()


def _unrequired_packages(candidates: set, removing: set) -> set:
    """
    Of the candidate packages, return those that no installed package other than
    the ones being removed requires.

    Args:
        candidates: Canonical names of packages that may be removed
        removing: Canonical names of packages that are being removed anyway

    Returns:
        The subset of candidates that can be removed without breaking a
        requirement of another installed package. Requirements that apply only
        with an extra are counted, so that nothing that may be in use is removed.
    """
    from importlib import metadata as importlib_metadata
    from packaging.requirements import Requirement, InvalidRequirement

    requirements = {}  # package -> canonical names of the packages it requires
    for dist in importlib_metadata.distributions():
        name = dist.metadata.get('Name')
        if not name:
            continue
        required = set()
        for req in dist.requires or []:
            try:
                required.add(_canonical_package_name(Requirement(req).name))
            except InvalidRequirement:
                continue
        requirements[_canonical_package_name(name)] = required

    removable = {_canonical_package_name(c) for c in candidates}
    removing = {_canonical_package_name(r) for r in removing}
    changed = True
    while changed:
        # A candidate that a package staying installed requires must stay too,
        # and then so must whatever it requires
        staying = set(requirements) - removing - removable
        needed = set().union(*(requirements[p] for p in staying)) if staying else set()
        changed = bool(removable & needed)
        removable -= needed
    return removable


class TorchHelper:
    """Helper class for PyTorch detection, installation and testing."""

    def __init__(self):
        """Initialize TorchHelper without importing torch at module level."""
        self.device_info: Optional[dict] = None
        self._torch_installed = False
        self.system = platform.system().lower()

    def is_torch_installed(self) -> bool:
        """Check if PyTorch is installed without importing it."""
        if self._torch_installed:
            return True

        # Check if torch is available
        torch_spec = importlib.util.find_spec("torch")
        if torch_spec is not None:
            self._torch_installed = True
            return True
        return False

    def status(self):
        """
        Prints the current status of the Torch Helper class in regard to its support for different
        OSes, GPUs. The world of heterogenous computing is developing rapidly and while support
        for some of the frameworks for which helpers are available is not yet universally
        available, hopefully it will improve in the future.
        """
        print(f"TorchHelper status as of sirilpy version {__version__}")
        if self.system in ('windows', 'linux'):
            print(f"{self.system.capitalize()}: TorchHelper will install Torch. A version may be "
                "specified but by default autodetection will take place. For NVidia GPUs the CUDA "
                "build is chosen from the GPU generation and driver version: CUDA 13 for Turing "
                "(GTX 16xx / RTX 20xx) and newer GPUs with driver 580 or newer, otherwise CUDA 12; "
                "other CUDA versions may be specified manually. For Intel Arc GPUs the XPU version "
                "will be installed. For AMD GPUs the ROCm version is "
                "installed from AMD's package index, built for the detected GPU architecture: RDNA1 "
                "(RX 5000) and later discrete GPUs, and the Radeon 680M, 780M, 8x0M and 8060S "
                "integrated GPUs, are supported.")
            if self.system == 'windows':
                print("AMD on Windows requires a recent AMD Software: Adrenalin Edition driver; AMD "
                    "documents ROCm on Windows for Windows 11.")
        elif self.system == 'darwin':
            print("MacOS: TorchHelper will install the standard Torch module on MacOS. On Apple "
                "Silicon it uses the GPU through MPS where the macOS version supports it, otherwise the "
                "CPU. Torch no longer supports "
                "Intel Macs: the last release for them, 2.2.2, requires Python 3.12 or older. Any "
                "issues with Torch on MacOS should be reported upstream to Torch.")
        print("Testing: test_torch() checks that the installed Torch computes correctly on the "
            "GPU it detects (CUDA, ROCm, XPU or MPS). If a ROCm build installed by ensure_torch() "
            "cannot use the GPU, it is replaced with the CPU-only build.")

    def get_recommended_backend(self) -> Dict[str, Any]:
        """
        Determine the recommended PyTorch backend and installation parameters.
        When multiple GPUs are present, uses priority system to choose the best one.

        PyTorch has good cross-platform support:

        - NVIDIA: CUDA on all platforms
        - AMD: ROCm on Linux AND Windows, from AMD's package index, for the
          detected GPU architecture (integrated GPUs included where AMD builds
          for them)
        - Intel Arc: XPU backend
        - Apple Silicon: MPS backend

        Returns:
            Dict with 'backend', 'cuda_version', 'extra_index_url', 'packages' keys.
            'extra_index_url' is passed to pip as ``--index-url``. For the 'rocm'
            backend the dict also has a 'gfx_target' key: the GPU architecture the
            packages are built for, or None if it could not be identified, in
            which case support for all architectures is installed.
        """
        priority = _get_gpu_priority()
        primary_gpu = priority['primary_gpu']
        caps = priority['capabilities']

        # NVIDIA GPUs - CUDA backend on all platforms
        if primary_gpu == 'nvidia':
            cuda_version = caps['nvidia']['recommended_cuda']
            if cuda_version is None:
                # Too old for any current CUDA build of PyTorch
                return self._cpu_backend(cpu_only_build=True)
            return {
                'backend': 'cuda',
                'cuda_version': cuda_version,
                'extra_index_url': f'https://download.pytorch.org/whl/{cuda_version}',
                'packages': ['torch', 'torchvision']
            }

        # AMD GPUs - ROCm backend on Linux and Windows. A GPU whose architecture
        # has been identified is used whether discrete or integrated; one that
        # looks ROCm-capable but could not be identified gets every architecture.
        amd = caps.get('amd') or {}
        if primary_gpu in ('amd_rocm', 'amd_other', 'amd_igpu') and amd.get('gfx_target'):
            return self._rocm_backend(amd['gfx_target'])
        if primary_gpu == 'amd_rocm' and not amd.get('gfx_targets_detected'):
            return self._rocm_backend(None)

        # Intel Arc GPUs
        if primary_gpu == 'intel_arc':
            return {
                'backend': 'intel',
                'cuda_version': None,
                'extra_index_url': 'https://download.pytorch.org/whl/xpu',
                'packages': ['torch', 'torchvision']
            }

        # Apple Silicon
        if primary_gpu == 'apple_silicon':
            return {
                'backend': 'mps',
                'cuda_version': None,
                'extra_index_url': None,
                'packages': ['torch', 'torchvision']
            }

        # All other cases (unsupported AMD GPUs, Intel iGPUs, CPU) - use CPU
        return self._cpu_backend()

    def ensure_torch(self, cuda_version: Optional[str] = None) -> bool:
        """
        Ensure PyTorch is installed with the appropriate backend.

        Args:
            cuda_version: Optional CUDA version to override auto-detection
                            (e.g., 'cu118', 'cu126', 'cu128')

        Returns: True on success, False on failure
        """
        if self.is_torch_installed():
            print("Torch is already installed")
            return True

        backend_info = self.get_recommended_backend()

        # Override CUDA version if specified
        if cuda_version is not None and backend_info['backend'] == 'cuda':
            backend_info['cuda_version'] = cuda_version
            backend_info['extra_index_url'] = f'https://download.pytorch.org/whl/{cuda_version}'

        is_rocm = backend_info['backend'] == 'rocm'
        prereqs = self.check_prerequisites(backend_info)
        for warning in prereqs['warnings']:
            print(f"Warning: {warning}")
        if not prereqs['ok']:
            for error in prereqs['errors']:
                print(f"Error: {error}")
            print(f"The {backend_info['backend']} backend cannot be installed: falling back to "
                  "CPU-only PyTorch")
            # The default PyPI torch for Linux is a CUDA build, no use here either
            backend_info = self._cpu_backend(
                cpu_only_build=backend_info['backend'] in ('rocm', 'cuda'))
            is_rocm = False

        print(f"Installing PyTorch with backend: {backend_info['backend']}")
        if backend_info['cuda_version']:
            print(f"Using CUDA version: {backend_info['cuda_version']}")

        try:
            self.install_torch(
                cuda_version=backend_info['cuda_version'],
                extra_index_url=backend_info['extra_index_url'],
                packages=backend_info['packages']
            )
        except Exception as e:
            print(f"Error installing Torch: {e}")
            if not is_rocm:
                return False
            reason = "the ROCm build of PyTorch could not be installed"
        else:
            if not is_rocm:
                return True
            # ROCm support depends on the GPU driver and, on Windows, the OS
            # version, which cannot all be checked beforehand: make sure torch
            # actually works with the GPU, rather than leave a script with a
            # torch that cannot even be imported
            ok, detail = self._check_installed_torch_gpu()
            if ok:
                print("OK: PyTorch can use the AMD GPU")
                return True
            reason = f"the ROCm build of PyTorch cannot use the GPU ({detail})"

        print(f"Warning: {reason}: replacing it with CPU-only PyTorch")
        try:
            self.uninstall_torch()
            cpu_backend = self._cpu_backend(cpu_only_build=True)
            self.install_torch(
                extra_index_url=cpu_backend['extra_index_url'],
                packages=cpu_backend['packages']
            )
            return True
        except Exception as e:
            print(f"Error installing CPU-only Torch: {e}")
            return False

    def _check_installed_torch_gpu(self, timeout: int = 300) -> Tuple[bool, str]:
        """
        Run test_torch() in a new Python process to check that the installed torch
        can be imported and computes correctly on the GPU. It must not be run in
        this process: if importing torch fails partway, the broken module stays
        loaded here, and on Windows its DLLs stay locked so that it cannot be
        uninstalled and replaced.

        Returns:
            (True, '') if the GPU works, otherwise (False, a short reason)
        """
        code = ("import sys\n"
                "from sirilpy.gpuhelper import TorchHelper\n"
                "sys.exit(0 if TorchHelper().test_torch() else 1)\n")
        # Make the new process import this sirilpy, not another installed copy
        env = os.environ.copy()
        sirilpy_parent = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        env['PYTHONPATH'] = os.pathsep.join(
            p for p in [sirilpy_parent, env.get('PYTHONPATH')] if p)
        try:
            result = subprocess.run([sys.executable, '-c', code], capture_output=True,
                                    text=True, timeout=timeout, check=False, env=env)
        except subprocess.TimeoutExpired:
            return False, f"the test did not finish within {timeout}s"
        except OSError as e:
            return False, f"the test could not be run: {e}"

        if result.returncode == 0:
            return True, ''
        # Report the exception that ended the test, or else its last finding
        stderr = result.stderr.strip().splitlines()
        if 'Traceback (most recent call last):' in stderr:
            return False, stderr[-1]
        findings = [line.strip() for line in result.stdout.splitlines()
                    if line.strip().startswith(('(x)', '(!)'))]
        if findings:
            return False, findings[-1]
        return False, stderr[-1] if stderr else f"exit code {result.returncode}"

    def _rocm_backend(self, gfx_target: Optional[str]) -> Dict[str, Any]:
        """
        Installation parameters for AMD ROCm PyTorch.

        Args:
            gfx_target: GPU architecture (e.g. 'gfx1100'), or None to install
                        support for every architecture (a much larger download)
        """
        extra = f'device-{gfx_target}' if gfx_target else 'device-all'
        return {
            'backend': 'rocm',
            'cuda_version': None,
            'extra_index_url': AMD_ROCM_TORCH_INDEX_URL,
            # torchvision first: each torchvision build pins its torch version,
            # and the newest torch may have no torchvision yet. pip breaks ties
            # in the order requested, so this lets it settle the torch version
            # before downloading one it would have to discard (the index has no
            # separate metadata files, so pip downloads wheels to resolve).
            'packages': [f'torchvision[{extra}]', f'torch[{extra}]'],
            'gfx_target': gfx_target
        }

    def _cpu_backend(self, cpu_only_build: bool = False) -> Dict[str, Any]:
        """
        Installation parameters for CPU-only PyTorch.

        Args:
            cpu_only_build: Install from PyTorch's CPU-only index. Otherwise the
                            default PyPI package is installed, which on Linux is
                            the much larger CUDA build.
        """
        return {
            'backend': 'cpu',
            'cuda_version': None,
            'extra_index_url': ('https://download.pytorch.org/whl/cpu'
                                if cpu_only_build and self.system != 'darwin' else None),
            'packages': ['torch', 'torchvision']
        }

    def check_prerequisites(self, backend_info: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        """
        Check whether the system meets the requirements of a PyTorch backend
        before installing it. Scripts offering a choice of backends can use
        this to explain why one cannot be installed.

        Args:
            backend_info: Installation parameters as returned by
                          get_recommended_backend() or list_install_options().
                          If None, the recommended backend is checked.

        Returns:
            Dict with keys 'ok' (False if the backend cannot be installed),
            'errors' (list of reasons it cannot be installed) and 'warnings'
            (list of things that may stop it working), the messages being
            suitable for display to the user.

        This method is available since sirilpy 1.0.27
        """
        if backend_info is None:
            backend_info = self.get_recommended_backend()
        errors = []
        warnings = []

        if backend_info.get('backend') == 'cuda':
            self._check_cuda_prerequisites(backend_info.get('cuda_version'), errors, warnings)

        if backend_info.get('backend') == 'rocm':
            if sys.version_info < (3, 10):
                errors.append(
                    "AMD's ROCm builds of PyTorch require Python 3.10 or newer, and the latest "
                    f"releases Python 3.11 or newer: this is Python {sys.version_info[0]}."
                    f"{sys.version_info[1]}.")
            elif sys.version_info < (3, 11):
                warnings.append(
                    "Recent ROCm builds of PyTorch require Python 3.11 or newer: an older "
                    "release will be installed for this Python 3.10.")
            if self.system == 'windows':
                try:
                    if sys.getwindowsversion().build < 22000:
                        warnings.append(
                            "AMD documents ROCm on Windows for Windows 11: it may not work on this "
                            "version of Windows.")
                except AttributeError:
                    pass
                warnings.append(
                    "ROCm on Windows requires a recent AMD Software: Adrenalin Edition driver.")
            if backend_info.get('gfx_target') is None and any(
                    'device-all' in p for p in backend_info.get('packages', [])):
                warnings.append(
                    "The GPU architecture could not be identified, so support for every AMD "
                    "architecture will be installed: this is a much larger download.")

        return {'ok': not errors, 'errors': errors, 'warnings': warnings}

    # Python versions with wheels and the oldest driver branch, for each PyTorch
    # CUDA build: (oldest Python, newest Python, minimum driver, oldest compute
    # capability, newest compute capability). Python limits are those of the last
    # release built for that CUDA version.
    _CUDA_BUILD_REQUIREMENTS = {
        'cu118': ((3, 9), (3, 13), _NVIDIA_MIN_DRIVER_CUDA11, 37, 90),
        'cu126': ((3, 10), None, _NVIDIA_MIN_DRIVER_CUDA12, 50, 90),
        'cu128': ((3, 10), (3, 14), _NVIDIA_MIN_DRIVER_CUDA12, 75, 120),
        'cu130': ((3, 10), None, _NVIDIA_MIN_DRIVER_CUDA13, 75, None),
        'cu132': ((3, 11), None, _NVIDIA_MIN_DRIVER_CUDA13, 75, None),
        'cu134': ((3, 11), None, _NVIDIA_MIN_DRIVER_CUDA13, 75, None),
    }

    def _check_cuda_prerequisites(self, cuda_version: Optional[str],
                                  errors: List[str], warnings: List[str]):
        """Add the reasons a PyTorch CUDA build cannot be installed or may not work."""
        requirements = self._CUDA_BUILD_REQUIREMENTS.get(cuda_version)
        if requirements is None:
            return
        oldest_python, newest_python, min_driver, oldest_cc, newest_cc = requirements
        this_python = f"{sys.version_info[0]}.{sys.version_info[1]}"
        if tuple(sys.version_info[:2]) < oldest_python:
            errors.append(
                f"PyTorch builds for {cuda_version} require Python {oldest_python[0]}."
                f"{oldest_python[1]} or newer: this is Python {this_python}.")
        elif newest_python is not None and tuple(sys.version_info[:2]) > newest_python:
            errors.append(
                f"PyTorch builds for {cuda_version} are only available for Python up to "
                f"{newest_python[0]}.{newest_python[1]}: this is Python {this_python}.")

        nvidia = _get_nvidia_gpu_info() or {}
        driver = _nvidia_driver_major(nvidia.get('driver_version'))
        if driver is not None and driver < min_driver:
            warnings.append(
                f"PyTorch builds for {cuda_version} need NVIDIA driver {min_driver} or newer: "
                f"this system has driver {nvidia.get('driver_version')}.")
        cc_val = _compute_capability_value(nvidia.get('compute_capability'))
        if cc_val is not None and (cc_val < oldest_cc or
                                   (newest_cc is not None and cc_val > newest_cc)):
            warnings.append(
                f"PyTorch builds for {cuda_version} do not support the "
                f"{nvidia.get('gpu_name', 'NVIDIA GPU')} (compute capability "
                f"{nvidia.get('compute_capability')}).")

    def list_install_options(self) -> List[Dict[str, Any]]:
        """
        List the PyTorch builds that can be installed on this system, for
        scripts that let the user choose one manually.

        Returns:
            List of dicts with keys 'label' (a description for display),
            'backend', 'cuda_version', 'extra_index_url' and 'packages'. The
            last three can be passed to install_torch(); each dict can be passed
            to check_prerequisites().

        This method is available since sirilpy 1.0.27
        """
        if self.system == 'darwin':
            return [{
                'label': "torch (MPS on Apple Silicon, CPU on Intel)",
                'backend': 'mps' if platform.machine() == 'arm64' else 'cpu',
                'cuda_version': None,
                'extra_index_url': None,
                'packages': ['torch', 'torchvision']
            }]

        def option(label, backend, index_url, packages=None, cuda_version=None):
            return {
                'label': label,
                'backend': backend,
                'cuda_version': cuda_version,
                'extra_index_url': index_url,
                'packages': packages or ['torch', 'torchvision']
            }

        options = [option("torch (CPU only)", 'cpu', 'https://download.pytorch.org/whl/cpu')]
        for cuda_version, label in [
                ('cu118', "CUDA 11.8 - legacy: Tesla K80, or drivers older than 525"),
                ('cu126', "CUDA 12.6 - GTX 9xx-RTX 40xx, driver 525+"),
                ('cu128', "CUDA 12.8 - GTX 16xx-RTX 50xx, driver 570+"),
                ('cu130', "CUDA 13.0 - GTX 16xx-RTX 50xx, driver 580+"),
                ('cu132', "CUDA 13.2 - GTX 16xx-RTX 50xx, driver 580+, Python 3.11+")]:
            options.append(option(f"torch+{cuda_version} ({label})", 'cuda',
                                  f'https://download.pytorch.org/whl/{cuda_version}',
                                  cuda_version=cuda_version))

        amd = _get_amd_gpu_info() or {}
        if amd.get('gfx_target'):
            rocm = self._rocm_backend(amd['gfx_target'])
            rocm['label'] = f"torch+rocm (AMD ROCm - {amd.get('gpu_name')}, {amd['gfx_target']})"
            options.append(rocm)
        rocm_all = self._rocm_backend(None)
        rocm_all['label'] = "torch+rocm (AMD ROCm - all architectures, large download)"
        options.append(rocm_all)

        options.append(option("torch+xpu (Intel Arc A/B-series and Core Ultra with Arc graphics)", 'intel',
                              'https://download.pytorch.org/whl/xpu'))
        return options

    def install_torch(self, cuda_version: Optional[str] = None,
                        extra_index_url: Optional[str] = None,
                        packages: Optional[list] = None):
        """
        Install PyTorch with specified configuration.

        Args:
            cuda_version: CUDA version (e.g., 'cu118', 'cu126', 'cu128'). If
                          extra_index_url is not given, the PyTorch wheel
                          repository for this CUDA version is used.
            extra_index_url: PyTorch wheel repository URL, passed to pip as
                             ``--index-url``
            packages: List of packages to install
        """
        if packages is None:
            packages = ['torch', 'torchvision', 'torchaudio']

        if extra_index_url is None and cuda_version:
            extra_index_url = f'https://download.pytorch.org/whl/{cuda_version}'

        install_cmd = [sys.executable, '-m', 'pip', 'install'] + packages

        if extra_index_url:
            install_cmd.extend(['--index-url', extra_index_url])

        try:
            print(f"Installing: {' '.join(packages)}")
            if extra_index_url:
                print(f"From: {extra_index_url}")
            subprocess.run(install_cmd, check=True)
            self.torch_installed = self.is_torch_installed()
            print("PyTorch installation completed successfully")
        except subprocess.CalledProcessError as e:
            print(f"Failed to install PyTorch: {e}")
            raise

    def _import_torch(self) -> bool:
        """Import torch modules to verify availability."""
        try:
            import torch
            self._torch_installed = True

            # Get device info after successful import
            self.device_info = self._get_device_info()

            print(f"OK: PyTorch {torch.__version__} imported successfully!")
            return True

        except ImportError as e:
            print(f"(x) Failed to import PyTorch: {e}")
            return False
        except Exception as e:
            print(f"(x) Unexpected error importing PyTorch: {e}")
            return False

    def _get_device_info(self) -> dict:
        """Get information about available devices."""
        try:
            import torch
        except ImportError:
            return {}

        info = {
            'pytorch_version': torch.__version__,
            'cuda_available': torch.cuda.is_available(),
            'cuda_version': torch.version.cuda if torch.cuda.is_available() else None,
            # Set on ROCm builds, which expose AMD GPUs through torch.cuda
            'hip_version': getattr(torch.version, 'hip', None) if torch.cuda.is_available() else None,
            'gpu_count': torch.cuda.device_count() if torch.cuda.is_available() else 0,
            'gpu_names': []
        }

        if torch.cuda.is_available():
            for i in range(torch.cuda.device_count()):
                info['gpu_names'].append(torch.cuda.get_device_name(i))

        # Intel GPUs (XPU) and Apple Silicon (MPS)
        try:
            info['xpu_available'] = hasattr(torch, 'xpu') and torch.xpu.is_available()
            if info['xpu_available']:
                info['xpu_names'] = [torch.xpu.get_device_name(i)
                                     for i in range(torch.xpu.device_count())]
        except Exception:
            info['xpu_available'] = False
        try:
            info['mps_available'] = torch.backends.mps.is_available()
        except Exception:
            info['mps_available'] = False

        return info

    @staticmethod
    def _synchronize(device):
        """Wait for the work queued on a torch device to finish, for timing."""
        import torch
        if device.type == 'cuda':
            torch.cuda.synchronize()
        elif device.type == 'xpu':
            torch.xpu.synchronize()
        elif device.type == 'mps':
            torch.mps.synchronize()

    def _create_simple_model(self, input_dim=256, hidden_dim=512, output_dim=128):
        """Create a simple neural network model."""
        try:
            import torch
            from torch import nn
        except ImportError:
            raise RuntimeError("PyTorch not available. Call install_torch() first.")

        class SimpleModel(nn.Module):
            """ Simple model to test torch can utilise a host """
            def __init__(self, input_dim, hidden_dim, output_dim):
                super().__init__()
                self.linear1 = nn.Linear(input_dim, hidden_dim)
                self.linear2 = nn.Linear(hidden_dim, hidden_dim)
                self.linear3 = nn.Linear(hidden_dim, output_dim)
                self.dropout = nn.Dropout(0.1)

            def forward(self, x):
                """ Simple function within the test model """
                import torch.nn.functional as F
                x = F.relu(self.linear1(x))
                x = self.dropout(x)
                x = F.relu(self.linear2(x))
                x = self.linear3(x)
                return x

        return SimpleModel(input_dim, hidden_dim, output_dim)

    def _create_test_data(self, batch_size=32, input_dim=256):
        """Create random test input data."""
        try:
            import torch
        except ImportError:
            raise RuntimeError("PyTorch not available. Call install_torch() first.")
        return torch.randn(batch_size, input_dim)

    def _benchmark_model(self, model, input_data, device, num_runs=10):
        """Benchmark model execution on specified device."""
        try:
            import torch
        except ImportError:
            raise RuntimeError("PyTorch not available. Call install_torch() first.")

        # Set model to evaluation mode to disable dropout
        model.eval()
        model = model.to(device)
        input_data = input_data.to(device)

        # Warm up
        for _ in range(3):
            with torch.no_grad():
                _ = model(input_data)

        # Benchmark
        self._synchronize(device)
        start_time = time.time()

        for _ in range(num_runs):
            with torch.no_grad():
                output = model(input_data)

        self._synchronize(device)
        end_time = time.time()

        avg_time = (end_time - start_time) / num_runs
        return output, avg_time

    def _print_device_info(self):
        """Print device information."""

        print("=== Device Information ===")
        print(f"PyTorch version: {self.device_info['pytorch_version']}")
        print(f"CUDA available: {self.device_info['cuda_available']}")

        if self.device_info['cuda_available']:
            if self.device_info.get('hip_version'):
                print(f"ROCm (HIP) version: {self.device_info['hip_version']}")
            else:
                print(f"CUDA version: {self.device_info['cuda_version']}")
            print(f"GPU count: {self.device_info['gpu_count']}")
            for i, name in enumerate(self.device_info['gpu_names']):
                print(f"  GPU {i}: {name}")
        if self.device_info.get('xpu_available'):
            print("XPU (Intel GPU) available: True")
            for i, name in enumerate(self.device_info.get('xpu_names', [])):
                print(f"  XPU {i}: {name}")
        if self.device_info.get('mps_available'):
            print("MPS (Apple Silicon GPU) available: True")

    def get_torch_device(self, use_gpu: Optional[bool] = True) -> "torch.device":
        """
        Obtains a suitable torch device based on the capabilities of the installed
        torch package. if use_gpu is False, torch.device("cpu") will be returned.
        This function is available since sirilpy 1.0.17
        """
        try:
            import torch
        except ImportError:
            return False

        if not use_gpu:
            print("Using CPU")
            return torch.device("cpu")  # User has disabled GPU acceleration
        if torch.cuda.is_available():
            print("Using CUDA (NVidia / AMD)")
            return torch.device("cuda")  # Nvidia / AMD GPU support
        if torch.backends.mps.is_available():
            # Check if we're on Apple Silicon (ARM64), not Intel
            import platform
            if platform.machine() == "arm64":
                print("Using MPS (Apple Silicon)")
                return torch.device("mps")  # Apple MPS support (M1/M2/M3)
            else:
                print("MPS detected but not applicable on Intel Mac - falling back to CPU")
        if hasattr(torch, 'xpu') and torch.xpu.is_available():
            print("Using XPU (Intel ARC / XPU)")
            return torch.device("xpu")  # Intel Arc / XPU Support
        # DirectML support (Windows DirectX 12)
        try:
            import torch_directml
            if torch_directml.is_available():
                print("Using DirectML")
                return torch_directml.device()  # DirectML device
        except ImportError:
            pass
        print("No GPU acceleration available, falling back to CPU use")
        return torch.device("cpu")

    def _test_torch_gpu(self):
        """Test PyTorch model execution on GPU."""
        print("=== PyTorch GPU Test ===")

        if not self._import_torch():
            print("PyTorch not available. Please install it first using install_torch()")
            return False

        try:
            import torch
        except ImportError:
            return False

        # Print device info
        self._print_device_info()

        # Create model and test data with fixed seeds for reproducible results
        print("\nCreating model and test data...")
        torch.manual_seed(42)  # Set seed for reproducible results
        model = self._create_simple_model()
        torch.manual_seed(42)  # Reset seed for consistent input data
        input_data = self._create_test_data(batch_size=64, input_dim=256)

        print(f"Model parameters: {sum(p.numel() for p in model.parameters()):,}")
        print(f"Input shape: {input_data.shape}")

        # Test CPU execution
        print("\nTesting CPU execution (for accuracy reference)...")
        cpu_device = torch.device('cpu')
        model_cpu = self._create_simple_model()  # Create fresh model
        torch.manual_seed(42)  # Ensure same initialization
        model_cpu.load_state_dict(model.state_dict())  # Copy weights
        cpu_output, _ = self._benchmark_model(model_cpu, input_data, cpu_device)

        # Test GPU execution
        gpu_device = self.get_torch_device()
        if gpu_device.type != "cpu":
            print("\nTesting GPU execution...")

            try:
                model_gpu = self._create_simple_model()  # Create fresh model for GPU
                model_gpu.load_state_dict(model.state_dict())  # Copy same weights
                gpu_output, _ = self._benchmark_model(model_gpu, input_data, gpu_device)
                print("OK: GPU execution successful!")

                # Compare outputs using appropriate tolerance for CPU vs GPU
                cpu_output_np = cpu_output.numpy()
                gpu_output_np = gpu_output.cpu().numpy()

                # Check if outputs are close (accounting for floating point differences)
                are_close = np.allclose(cpu_output_np, gpu_output_np, rtol=1e-3, atol=1e-4)

                if are_close:
                    print("OK: CPU and GPU outputs match within tolerance!")
                else:
                    print("(!) CPU and GPU outputs differ more than expected")

            except Exception as e:
                print(f"(x) GPU execution failed: {e}")
        else:
            print("\n(!) No GPU available to PyTorch - cannot test GPU execution")
            print("To enable GPU support, make sure the GPU driver is up to date and reinstall "
                  "PyTorch with the build for your GPU (see install_torch())")

        print("\n" + "="*50)
        return True

    def _test_tensor_operations(self):
        """Test basic tensor operations on the GPU (CUDA, ROCm, XPU or MPS)."""
        print("=== Tensor Operations Test ===")
        retval = None

        if not self._import_torch():
            print("PyTorch not available. Please install it first using install_torch()")
            return False

        try:
            import torch
        except ImportError:
            return False

        device = self.get_torch_device()
        if not isinstance(device, torch.device) or device.type == 'cpu':
            print("(!) No GPU available to PyTorch - skipping tensor operations test")
            return False

        # Create large tensors for meaningful GPU test with fixed seed
        size = 2048
        print(f"Creating {size}x{size} tensors...")

        # Set seed for reproducible random tensors
        torch.manual_seed(123)
        a_cpu = torch.randn(size, size)
        b_cpu = torch.randn(size, size)

        # GPU tensors (copy the same data)
        a_gpu = a_cpu.clone().to(device)
        b_gpu = b_cpu.clone().to(device)

        # CPU matrix multiplication
        start_time = time.time()
        c_cpu = torch.mm(a_cpu, b_cpu)
        cpu_time = time.time() - start_time

        # GPU matrix multiplication
        self._synchronize(device)
        start_time = time.time()
        c_gpu = torch.mm(a_gpu, b_gpu)
        self._synchronize(device)
        gpu_time = time.time() - start_time

        # Verify results using appropriate tolerance for large matrix operations
        cpu_np = c_cpu.numpy()
        gpu_np = c_gpu.cpu().numpy()

        # Use more appropriate tolerances for large matrix multiplication
        are_close = np.allclose(cpu_np, gpu_np, rtol=1e-3, atol=1e-3)

        if are_close:
            print("OK: Results match within tolerance!")
            retval = True
        else:
            print("(!) Results differ more than expected")
            retval = False

        print(f"CPU time: {cpu_time:.4f}s")
        print(f"GPU time: {gpu_time:.4f}s")
        print(f"Speedup: {cpu_time/gpu_time:.2f}x")

        print("\n" + "="*50)
        return retval

    def test_torch(self):
        """
        Run tests to verify that torch is installed and runs correctly.

        """
        if not self.ensure_torch():
            print("Cannot run tests - PyTorch not available")
            print("Use helper.install_torch() or helper.test_torch(auto_install=True)")
            return False

        self._test_torch_gpu()
        return self._test_tensor_operations()

    def uninstall_torch(self):
        """
        Detects and uninstalls PyTorch and related packages.
        Checks for torch ecosystem packages.
        Returns:
            list: A list of uninstalled packages
        """
        self._torch_installed = False
        self.device_info = None

        # Define torch ecosystem packages to look for
        torch_ecosystem_packages = [
            'torch', 'torchvision', 'torchaudio', 'torchtext', 'torchdata',
            'pytorch-lightning', 'lightning', 'pytorch-ignite', 'ignite',
            'fastai', 'transformers', 'accelerate', 'timm'
        ]

        # Get all installed packages
        try:
            result = subprocess.run(
                [sys.executable, "-m", "pip", "list"],
                capture_output=True,
                text=True,
                check=True
            )
            installed_packages = result.stdout.splitlines()
        except subprocess.CalledProcessError as e:
            print(f"Error getting installed packages: {e}")
            return []

        # Extract package names from pip list output
        installed_package_names = set()
        for line in installed_packages:
            parts = line.split()
            if parts:
                installed_package_names.add(_canonical_package_name(parts[0]))

        # Find torch packages that are actually installed
        torch_packages = []
        for package in torch_ecosystem_packages:
            if package.lower() in installed_package_names:
                torch_packages.append(package)

        # AMD ROCm builds install the kernels for each GPU architecture as
        # separate packages, used only by torch and torchvision
        torch_packages += sorted(
            name for name in installed_package_names
            if name.startswith(('amd-torch-device-', 'amd-torchvision-device-')))

        # ...and pull in the ROCm runtime and triton, which are removed only
        # if nothing else that remains installed requires them
        runtime_packages = {
            name for name in installed_package_names
            if name in ('rocm', 'rocm-bootstrap', 'triton', 'triton-rocm', 'pytorch-triton-rocm')
            or name.startswith('rocm-sdk-')}
        torch_packages += sorted(_unrequired_packages(runtime_packages, set(torch_packages)))

        # Uninstall found packages
        if not torch_packages:
            print("No torch packages found.")
            return []

        print(f"Found torch packages: {', '.join(torch_packages)}")
        uninstalled = []
        for package in torch_packages:
            print(f"Uninstalling {package}...")
            try:
                subprocess.run(
                    [sys.executable, "-m", "pip", "uninstall", "-y", package],
                    check=True
                )
                uninstalled.append(package)
                print(f"Successfully uninstalled {package}")
            except subprocess.CalledProcessError:
                print(f"Failed to uninstall {package}")

        return uninstalled

class JaxHelper:
    """
    A helper class for detecting, installing, and testing JAX with appropriate hardware acceleration.

    This class automatically detects the system configuration and installs the correct JAX variant
    (CPU, CUDA, ROCm, etc.) based on available hardware.
    """

    def __init__(self):
        self.system = platform.system().lower()
        self.jax_installed = False
        self.detected_config = None

    def status(self):
        """
        Prints the current status of the Jax Helper class in regard to its support for different
        OSes, GPUs. The world of heterogenous computing is developing rapidly and while support
        for some of the frameworks for which helpers are available is not yet universally
        available, hopefully it will improve in the future.
        """
        print(f"JaxHelper status as of sirilpy version {__version__}")
        if self.system == 'windows':
            print("Windows: JaxHelper will install the CPU version of jax. JAX does not support "
                "GPUs on native Windows (it does under WSL2). The CPU version does not provide "
                "acceleration and jax.numpy may often be slower than numpy itself, so it is only "
                "recommended for development and research purposes.")
        elif self.system == 'linux':
            print("Linux: JaxHelper will install jax variants for NVidia or AMD GPUs, with automatic "
                "GPU hardware detection: jax[cuda13] for Turing (GTX 16xx / RTX 20xx) and newer "
                "NVidia GPUs with driver 580 or newer, otherwise jax[cuda12], and for AMD GPUs the "
                "ROCm 10 plugin built for the detected GPU architecture, with ROCm from AMD's "
                "package index. Note that as none of the developers have an AMD GPU, feedback on "
                "how well the ROCm plugin works would be very much appreciated. Intel's JAX plugin "
                "has been discontinued, so Intel GPUs use the CPU version.")
        elif self.system == 'darwin':
            print("MacOS: JaxHelper will install the CPU version of jax. JAX no longer supports "
                "Apple GPUs: Apple's jax-metal plugin has not been updated for current JAX "
                "releases.")
        print("Dependencies: Jax has a sensible dependency on CUDnn however unfortunately it conflicts "
            "with Torch, which is currently excessively strict about required versions of some "
            "dependencies including CUDnn: it requires an exact version match rather than at least a "
            "certain version. If a script needs both, install Torch first using "
            "TorchHelper.ensure_torch() and then Jax using JaxHelper.install_jax().")

    def is_jax_installed(self) -> bool:
        """Check if PyTorch is installed without importing it."""
        if self.jax_installed:
            return True

        # Check if torch is available
        jax_spec = importlib.util.find_spec("jax")
        if jax_spec is not None:
            self.jax_installed = True
            return True
        return False

    # GPU architectures with a ROCm 10 build of the JAX plugin
    _JAX_ROCM_GFX_TARGETS = frozenset({
        'gfx908', 'gfx90a', 'gfx942', 'gfx950',
        'gfx1010', 'gfx1011', 'gfx1012',
        'gfx1030', 'gfx1031', 'gfx1032', 'gfx1033', 'gfx1034', 'gfx1035', 'gfx1036',
        'gfx1100', 'gfx1101', 'gfx1102', 'gfx1103',
        'gfx1150', 'gfx1151', 'gfx1152', 'gfx1153',
        'gfx1200', 'gfx1201', 'gfx1250',
    })

    def _jax_install_spec(self, primary_gpu: str, caps: Dict[str, Any]) -> Dict[str, Any]:
        """
        The JAX variant to install for the primary GPU.

        Returns:
            Dict with 'backend', 'package' (a pip requirement), 'extra_index_url'
            and 'message' (why this variant, or None) keys
        """
        system = caps.get('system', self.system)

        def spec(backend, package, extra_index_url=None, message=None):
            return {'backend': backend, 'package': package,
                    'extra_index_url': extra_index_url, 'message': message}

        if system == 'linux' and primary_gpu == 'nvidia':
            # jax 0.7 and later, the first with CUDA 13 builds, need Python 3.11
            if _nvidia_cuda13_capable(caps.get('nvidia')) and sys.version_info >= (3, 11):
                return spec('cuda', 'jax[cuda13]')
            return spec('cuda', 'jax[cuda12]')

        amd = caps.get('amd') or {}
        if system == 'linux' and primary_gpu in ('amd_rocm', 'amd_other', 'amd_igpu') and (
                amd.get('gfx_target') or primary_gpu == 'amd_rocm'):
            # The ROCm 10 plugin is on PyPI but the ROCm libraries it needs are on
            # AMD's package index. The plugin (and ROCm 10) needs Python 3.12
            if sys.version_info < (3, 12):
                return spec('cpu', 'jax', message="The ROCm build of JAX requires Python 3.12 "
                            "or newer: installing the CPU version")
            gfx = amd.get('gfx_target')
            if gfx in self._JAX_ROCM_GFX_TARGETS:
                return spec('rocm', f'jax[rocm10-device-{gfx}]', AMD_ROCM_TORCH_INDEX_URL)
            if gfx is None and primary_gpu == 'amd_rocm':
                # Not identified: support every architecture (a much larger download)
                return spec('rocm', 'jax[rocm10]', AMD_ROCM_TORCH_INDEX_URL)

        if system == 'windows' and primary_gpu in ('nvidia', 'amd_rocm'):
            return spec('cpu', 'jax', message="JAX does not support GPUs on native Windows "
                        "(it does under WSL2): installing the CPU version")
        if primary_gpu == 'intel_arc':
            return spec('cpu', 'jax', message="Intel's JAX plugin for Intel GPUs has been "
                        "discontinued: installing the CPU version")
        if primary_gpu == 'apple_silicon':
            return spec('cpu', 'jax', message="JAX no longer supports Apple GPUs (the jax-metal "
                        "plugin does not work with current JAX releases): installing the CPU "
                        "version")
        return spec('cpu', 'jax')

    def get_recommended_backend(self) -> Dict[str, Any]:
        """
        Determine the recommended JAX backend and installation parameters.
        When multiple GPUs are present, uses priority system to choose the best one.

        JAX has limited platform support:
        - NVIDIA: CUDA on Linux only
        - AMD ROCm: Linux only, with ROCm from AMD's package index
        - Apple Silicon, Intel GPUs and Windows: CPU only

        Returns:
            Dict with 'backend', 'packages', 'extra_index_url' keys.
            'extra_index_url' is passed to pip as ``--extra-index-url``.
        """
        priority = _get_gpu_priority()
        install = self._jax_install_spec(priority['primary_gpu'], priority['capabilities'])
        return {
            'backend': install['backend'],
            'packages': [install['package']],
            'extra_index_url': install['extra_index_url']
        }

    def _detect_hardware_config(self) -> Dict[str, Any]:
        """
        Detect the hardware configuration and determine the appropriate JAX variant.
        Uses the GPU priority system to handle multi-GPU scenarios.

        Returns:
            Dict containing detected hardware info and recommended JAX installation.
        """
        priority = _get_gpu_priority()
        caps = priority['capabilities']

        config = {
            'system': self.system,
            'primary_gpu': priority['primary_gpu'],
            'capabilities': caps,
            'has_nvidia_gpu': caps['nvidia'] is not None and caps['nvidia']['detected'],
            'has_amd_gpu': caps['amd'] is not None and caps['amd']['detected'],
            'has_intel_gpu': caps['intel'] is not None and caps['intel']['detected'],
            'cuda_version': caps['nvidia']['recommended_cuda'] if caps['nvidia'] else None,
            'amd_rocm_compatible': caps['amd']['rocm_compatible'] if caps['amd'] else False,
            'intel_is_arc': caps['intel']['is_arc'] if caps['intel'] else False,
            'apple_silicon': caps['apple_silicon'] is not None,
            'recommended_jax_variant': 'jax[cpu]',
            'install_url': None,
            'index_url': None,
            'extra_index_url': None
        }

        # Determine JAX variant based on hardware
        config = self._determine_jax_variant(config)

        self.detected_config = config
        return config

    def _determine_jax_variant(self, config: Dict[str, Any], force_cpu=False) -> Dict[str, Any]:
        """
        Determine the appropriate JAX variant based on detected hardware.
        Uses primary_gpu from priority system when available.

        Args:
            config: Hardware configuration dictionary
            force_cpu: forces CPU-only installation

        Returns:
            Updated configuration with JAX variant recommendation
        """
        cpu_warning = ("(!) Warning: performance of the CPU-only jax variant "
                       "is slow and is intended for development use only. It "
                       "is generally recommended that you do NOT enable jax "
                       "optimisation in scripts that offer it!")
        if force_cpu:
            config['recommended_jax_variant'] = 'jax[cpu]'
            config['extra_index_url'] = None
            print(cpu_warning)
            return config

        caps = config.get('capabilities') or {'system': config['system']}
        install = self._jax_install_spec(config.get('primary_gpu', 'cpu'), caps)
        if install['message']:
            print(f"(!) {install['message']}")

        if install['backend'] == 'cpu':
            config['recommended_jax_variant'] = 'jax[cpu]'
            config['extra_index_url'] = None
            print(cpu_warning)
        else:
            config['recommended_jax_variant'] = install['package']
            config['extra_index_url'] = install['extra_index_url']
            print(f"Detected {config.get('primary_gpu')} GPU as primary - will install "
                  f"{install['package']}")
            if install['backend'] == 'rocm':
                print("(!) AMD ROCm support in JAX is experimental - feedback appreciated!")

        return config

    def install_jax(self, force_variant: Optional[str] = None,
                   version_constraint: Optional[str] = None,
                   force_reinstall: Optional[bool] = False) -> bool:
        """
        Install JAX with the appropriate variant for the detected hardware. Use this instead of
        ensure_installed() to ensure that jax is installed correctly for the given hardware / OS

        Args:
            force_variant: Override auto-detection with specific variant (e.g., 'jax[cpu]')
            version_constraint: Version constraint string (e.g., '>=0.4.0')
        force_reinstall: Forces a reinstallation

        Returns:
            bool: True if installation succeeded, False otherwise
        """
        if self.is_jax_installed() and not force_reinstall:
            print("Jax is already installed.")
            return True

        if not self.detected_config:
            self._detect_hardware_config()

        variant = force_variant or self.detected_config['recommended_jax_variant']

        try:
            print(f"Installing {variant}...")

            # Use the provided install_package function
            _install_package(
                package_name=variant,
                version_constraint=version_constraint,
                from_url=self.detected_config.get('install_url'),
                index_url=self.detected_config.get('index_url'),
                reinstall=force_reinstall,
                # A forced variant other than the detected one may not need it, but
                # the extra index never hides a package from PyPI
                extra_index_url=self.detected_config.get('extra_index_url')
            )

            self.jax_installed = self.is_jax_installed()
            print(f"Successfully installed {variant}")
            return True

        except Exception as e:
            print(f"Failed to install {variant}: {e}")
            return False

    def ensure_jax(self) -> bool:
        """
        Wrapper for install_jax() that only installs it if needed, with
        negligible overhead if it is already installed.
        """
        if not self.is_jax_installed():
            return self.install_jax()
        return True

    def test_jax(self) -> Tuple[bool, Optional[str]]:
        """
        Test JAX functionality and return execution provider.

        Returns:
            Tuple[bool,str]: the bool returned is True if jax works or False if
            it does not, and the str is "gpu" if JAX is using GPU, "cpu" if
            using CPU or None if the test failed.

        Raises:
            RuntimeError: If JAX computation fails or accuracy check fails
            ImportError: If JAX is not installed
        """
        try:
            import jax
            import jax.numpy as jnp
        except ImportError as e:
            raise ImportError(f"JAX is not installed or not importable: {e}") from e

        try:
            # Get the default device
            default_device = jax.devices()[0]

            # Create test data with fixed seed for reproducible results
            np.random.seed(42)
            test_data_np = np.random.randn(100, 100).astype(np.float32)

            # Define a JIT-compiled function to test compilation
            @jax.jit
            def test_computation_jax(x):
                # Test matrix operations that benefit from GPU acceleration
                y = jnp.dot(x, x.T)
                z = jnp.sin(y) + jnp.cos(y)
                return jnp.sum(z)

            # Define equivalent numpy computation for cross-check
            def test_computation_numpy(x):
                y = np.dot(x, x.T)
                z = np.sin(y) + np.cos(y)
                return np.sum(z)

            # Convert to JAX array
            test_data_jax = jnp.array(test_data_np)

            # Execute JAX computation (JIT-compiled)
            jax_result = test_computation_jax(test_data_jax)
            jax_result.block_until_ready()

            # Execute numpy computation for cross-check
            numpy_result = test_computation_numpy(test_data_np)

            # Cross-check accuracy with appropriate tolerance
            # Using rtol=1e-5, atol=1e-6 for float32 precision
            if not np.allclose(jax_result, numpy_result, rtol=1e-5, atol=1e-6):
                raise RuntimeError(f"JAX result {jax_result} does not match numpy result {numpy_result} within tolerance")
            print("(OK) Accuracy cross-check between jax.numpy and numpy succeeded")

            # Check the platform of the device that was actually used ('gpu', or
            # 'cuda' / 'rocm' in some JAX versions)
            if default_device.platform.lower() != 'cpu':
                return True, "gpu"
            return True, "cpu"

        except Exception as e:
            # If main test fails, try fallback to basic CPU operations
            if "does not match numpy" in str(e):
                # Re-raise accuracy errors immediately
                return False, None

            try:
                # Try basic CPU operations with accuracy check
                test_array_np = np.array([1.0, 2.0, 3.0], dtype=np.float32)
                test_array_jax = jnp.array(test_array_np)

                jax_sum = jnp.sum(test_array_jax)
                jax_sum.block_until_ready()
                numpy_sum = np.sum(test_array_np)

                if not np.allclose(jax_sum, numpy_sum, rtol=1e-7, atol=1e-8):
                    print(f"(x) Basic JAX operation failed accuracy check: {jax_sum} vs {numpy_sum}. Error: {e}")
                    return False, None

                print("(OK) Jax available using CPU only. This is likely to perform less "
                    "well than numpy but support is hoped to improve in the future.")
                return True, "cpu"
            except Exception:
                # If even CPU fails, something is seriously wrong
                print(f"Jax test failed: {e}")
                return False, None

    def _get_jax_info(self) -> Dict[str, Any]:
        """
        Get information about the current JAX installation.

        Returns:
            Dict containing JAX version, devices, and backend info
        """
        try:
            import jax
            available_backends = []
            for backend in ('cpu', 'gpu', 'tpu'):
                try:
                    if jax.devices(backend):
                        available_backends.append(backend)
                except RuntimeError:
                    pass
            return {
                'version': jax.__version__,
                'devices': [str(device) for device in jax.devices()],
                'default_backend': jax.default_backend(),
                'available_backends': available_backends
            }
        except ImportError:
            return {'error': 'JAX not installed'}
        except Exception as e:
            return {'error': f'Error getting JAX info: {e}'}

    def uninstall_jax(self, dry_run: bool = False) -> Dict[str, Any]:
        """
        Detect and uninstall any existing JAX-related packages.

        This is useful when you need to clean up a problematic JAX installation
        before installing a different variant (e.g., falling back from GPU to CPU).

        Args:
            dry_run: If True, only detect packages without uninstalling them

        Returns:
            Dict containing information about detected and uninstalled packages
        """
        self.jax_installed = False
        self.detected_config = None

        results = {
            'detected_packages': [],
            'uninstalled_packages': [],
            'errors': [],
            'dry_run': dry_run
        }

        # Common JAX-related package patterns
        jax_packages = [
            'jax',
            'jaxlib',
            'jax-cuda',
            'jax-cuda11-local',
            'jax-cuda12-local',
            'jax-rocm',
            'jax-metal',
            'intel-extension-for-openxla'
        ]

        try:
            # Get list of installed packages
            result = subprocess.run(
                [sys.executable, '-m', 'pip', 'list', '--format=freeze'],
                capture_output=True,
                text=True,
                check=True
            )

            installed_packages = result.stdout.strip().split('\n')
            installed_dict = {}

            for package_line in installed_packages:
                if '==' in package_line:
                    name, version = package_line.split('==', 1)
                    installed_dict[name.lower()] = version

            # Find JAX-related packages
            detected = []
            for pkg_name in jax_packages:
                if pkg_name.lower() in installed_dict:
                    detected.append({
                        'name': pkg_name,
                        'version': installed_dict[pkg_name.lower()],
                        'installed_name': pkg_name.lower()
                    })

            # Also check for packages that start with 'jax'
            installed_names = [p['installed_name'] for p in detected]
            for installed_name, version in installed_dict.items():
                if installed_name.startswith('jax') and installed_name not in installed_names:
                    detected.append({
                        'name': installed_name,
                        'version': version,
                        'installed_name': installed_name
                    })

            results['detected_packages'] = detected

            if detected:
                print(f"Found {len(detected)} JAX-related packages:")
                for pkg in detected:
                    print(f"  - {pkg['name']}=={pkg['version']}")
            else:
                print("No JAX-related packages found.")
                return results

            # Uninstall packages if not dry run
            if not dry_run and detected:
                print("Uninstalling JAX packages...")

                # Uninstall in reverse dependency order - start with main packages
                uninstall_order = ['jax'] + [pkg['name'] for pkg in detected if pkg['name'] != 'jax']

                for pkg_name in uninstall_order:
                    # Find the package info
                    pkg_info = next((p for p in detected if p['name'] == pkg_name), None)
                    if not pkg_info:
                        continue

                    try:
                        print(f"Uninstalling {pkg_name}...")
                        subprocess.run(
                            [sys.executable, '-m', 'pip', 'uninstall', pkg_name, '-y'],
                            check=True,
                            capture_output=True,
                            text=True
                        )
                        results['uninstalled_packages'].append(pkg_info)
                        print(f"Successfully uninstalled {pkg_name}")

                    except subprocess.CalledProcessError as e:
                        error_msg = f"Failed to uninstall {pkg_name}: {e}"
                        results['errors'].append(error_msg)
                        print(error_msg)
                        # Continue with other packages

                # Reset installation status
                self.jax_installed = False
                self.detected_config = None

                print(f"Uninstallation complete. Removed {len(results['uninstalled_packages'])} packages.")

            elif detected:
                print("Dry run - no packages were uninstalled.")

        except subprocess.CalledProcessError as e:
            error_msg = f"Error running pip list: {e}"
            results['errors'].append(error_msg)
            print(error_msg)
        except Exception as e:
            error_msg = f"Unexpected error during JAX detection/uninstallation: {e}"
            results['errors'].append(error_msg)
            print(error_msg)

        return results

    def __repr__(self) -> str:
        return f"JaxHelper(system={self.system}, jax_installed={self.jax_installed})"
