from extensions.ditau.vertex_inputs import check_vertex


def test_particle_links_require_collection_identity_bounds_distinctness_and_charge():
    charges = [-1, 1, 1, 0]
    assert check_vertex(0, 3, [7]*3, [1, 2, 0], 7, charges)
    for ids, indices in (([7,8], [1,2]), ([7,7], [4,1]), ([7,7], [-1,1]),
                         ([7,7], [0,3]), ([7,7], [0,0])):
        assert not check_vertex(0, 2, ids, indices, 7, charges)
