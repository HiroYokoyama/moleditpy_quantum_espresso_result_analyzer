"""Shared access to the one settings.json beside this package.

Every dialog keeps its own top-level key in that single file, so a save must
merge into what is already on disk instead of replacing it — otherwise closing
one dialog discards every other dialog's settings.

The path is always passed in rather than derived from this module's __file__:
the dialog tests redirect their own module's __file__ at a temp dir to keep the
suite from writing into the package source tree, and that seam only works if
the path still comes from the caller.
"""

import json
import logging
import os

from .utils import save_json_atomic


def _read(path):
    """(settings mapping, None) or ({}, "unreadable" / "corrupt") for a file that cannot be used."""
    if not os.path.exists(path):
        return {}, None
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    except OSError as e:
        logging.warning("Could not read settings from %s: %s", path, e)
        return {}, "unreadable"
    except ValueError as e:
        logging.warning("Could not read settings from %s: %s", path, e)
        return {}, "corrupt"
    if not isinstance(data, dict):
        logging.warning("Settings file %s is not a JSON object; ignoring it", path)
        return {}, "corrupt"
    return data, None


def load_all(path):
    """Return the whole settings mapping, or {} if it is missing or unusable."""
    return _read(path)[0]


def load_section(path, key, default=None):
    """Return the mapping stored under *key*, or *default* ({} if unset)."""
    section = load_all(path).get(key)
    if not isinstance(section, dict):
        return {} if default is None else default
    return section


def save_section(path, key, values):
    """Merge *values* under *key*, preserving the other dialogs' sections.

    Returns True on success. Failures are logged rather than raised: settings
    are never important enough to take down the closeEvent that saves them.
    """
    data, problem = _read(path)
    if problem == "unreadable":
        # Writing now would replace every other window's settings with this one.
        logging.warning("Not saving %s settings: %s could not be read", key, path)
        return False
    if problem == "corrupt":
        kept = path + ".bad"
        try:
            os.replace(path, kept)
            logging.warning("Settings file %s was not valid JSON; kept it as %s", path, kept)
        except OSError as e:
            logging.warning("Not saving %s settings: moving the bad %s aside failed: %s", key, path, e)
            return False
    data[key] = values
    try:
        save_json_atomic(path, data)
        return True
    except (OSError, TypeError, ValueError) as e:
        logging.warning("Could not save %s settings to %s: %s", key, path, e)
        return False
