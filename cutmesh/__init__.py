"""cutmesh: octree cut-cell meshes for OpenFOAM from STL surfaces (closed, or with holes and a point in the fluid)."""

# The version of cutmesh.  rust/Cargo.toml carries the same (maturin takes the wheel's version
# from there; tests/test_version.py checks that both agree).
__version__ = "2.10.0"
