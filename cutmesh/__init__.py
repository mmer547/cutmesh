"""cutmesh: octree cut-cell meshes for OpenFOAM from STL surfaces (closed, or with holes and a point in the fluid)."""

# The version of cutmesh.  rust/Cargo.toml carries the same (maturin takes the wheel's version
# from there; tests/test_version.py checks that both agree).
__version__ = "2.18.3"

# The public names (cutmesh/api.py).  Everything else in the package is internal.
__all__ = ["CutmeshError", "Result", "__version__", "capabilities", "check", "get_schema", "mesh", "run", "validate"]


def __getattr__(name):
    """the names of the API on their first use: `import cutmesh` itself loads nothing"""
    if name in __all__:
        from . import api
        globals().update({k: getattr(api, k) for k in __all__ if k != "__version__"})
        return globals()[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(__all__))
