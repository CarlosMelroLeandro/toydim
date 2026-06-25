"""
ToyDIM — Python multibody dynamics library.

Quick start:
    from toydim.body   import RigidBody, BodyGeometry
    from toydim.joint  import FixJoint, SphericalJoint, RevoluteJoint, make_joint
    from toydim.system import MultibodySystem
    from toydim        import visualization
"""

from .system import MultibodySystem, WorldConfig
from .body   import RigidBody, BodyGeometry, Point, BodyVector, FlexNode, Motor
from .joint  import (FixJoint, FixSlideJoint, SphericalJoint,
                     RevoluteJoint, RevoluteJoint2,
                     PrismaticJoint, NormalV0Joint, make_joint)
from .math_utils import (rotation_matrix, euler_global, euler_local,
                          skew, projector, plane_dist)

__all__ = [
    "MultibodySystem", "WorldConfig",
    "RigidBody", "BodyGeometry", "Point", "BodyVector", "FlexNode", "Motor",
    "FixJoint", "FixSlideJoint", "SphericalJoint",
    "RevoluteJoint", "RevoluteJoint2",
    "PrismaticJoint", "NormalV0Joint", "make_joint",
    "rotation_matrix", "euler_global", "euler_local",
    "skew", "projector", "plane_dist",
]
