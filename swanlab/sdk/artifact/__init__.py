"""
@author: cunyue
@file: __init__.py
@time: 2026/12/1
@description: Artifact 公共入口
"""

from .api import log_artifact, use_artifact
from .entity import Artifact, ArtifactReference, ArtifactVersion

__all__ = ["Artifact", "ArtifactReference", "ArtifactVersion", "log_artifact", "use_artifact"]
