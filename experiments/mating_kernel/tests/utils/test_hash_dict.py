from mating_kernel.utils.hash_dict import hash_dict


def test_hash_dict():
    dict1 = {"a": 1, "b": 2}
    dict2 = {"b": 2, "a": 1}  # Same content, different order
    hash1 = hash_dict(dict1, length=10)
    assert len(hash1) == 10, f"Hash length is not 10: {len(hash1)}"
    hash2 = hash_dict(dict2, length=10)
    assert hash1 == hash2, f"Hashes do not match for same content: {hash1} vs {hash2}"
