import hashlib
import json


def hash_dict(d: dict, length: int = 12) -> str:
    """
    Hash a dictionary to create a unique identifier.
    The dictionary is first converted to a JSON string with sorted keys to ensure consistent hashing.
    """
    dict_str = json.dumps(d, sort_keys=True)
    hash_str = hashlib.sha256(dict_str.encode()).hexdigest()
    if length < len(hash_str):
        return hash_str[:length]  # Return the first `length` characters of the hash
    else:
        return (
            hash_str  # Return the full hash if length is greater than the hash length
        )
