import pickle

from find_ipctk import ipctk


def test_bindings_keep_their_public_module_path():
    assert ipctk.CollisionMesh.__module__ == "ipctk"
    assert pickle.loads(pickle.dumps(ipctk.CollisionMesh)) is ipctk.CollisionMesh


def test_submodules_import_by_their_public_names():
    from ipctk.ogc import TrustRegion

    assert TrustRegion.__module__ == "ipctk.ogc"

