#!/usr/bin/env python3
"""Checks notifications/script_repositories.json, the list of approved and blocked script
repositories that Siril downloads.

usage: check-script-repositories.py [git revision to compare with]
"""
import json
import subprocess
import sys

LIST = "notifications/script_repositories.json"
SCHEMA = "notifications/script_repositories.schema"


def key(url):
    """Same comparison as script_repo_url_key() in Siril, for addresses valid in the schema"""
    wildcard = url.endswith("/*")
    url = (url[:-2] if wildcard else url).removeprefix("https://").lower()
    return url.removesuffix(".git") + ("/" if wildcard else "")


def no_duplicate_keys(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate keys in an object")
    return result


def check(new, old):
    errors = []
    ids, urls = set(), {}
    for repo in new["repositories"]:
        if repo["id"] in ids:
            errors.append(f"the id {repo['id']} is used twice")
        ids.add(repo["id"])
        for url in [repo["url"], *repo.get("previous_urls", [])]:
            if key(url) in urls:
                errors.append(f"{url} is in {urls[key(url)]} and {repo['id']}")
            urls[key(url)] = repo["id"]
    if sum(repo.get("legacy", False) for repo in new["repositories"]) > 1:
        errors.append("there can only be one legacy repository")
    for block in new["blocked"]:
        blocked = key(block["url"])
        for url, repo in urls.items():
            if url == blocked or (blocked.endswith("/") and url.startswith(blocked)):
                print(f"note: {repo} is approved and blocked: it will be blocked")
        if "gitlab.com/free-astro/siril-scripts".startswith(blocked):
            errors.append(f"{block['url']} blocks the repository of the Siril team")
    if old:
        if new != old and new["serial"] != old["serial"] + 1:
            errors.append(f"serial must be {old['serial'] + 1}, not {new['serial']}")
        if old["repositories"] and not new["repositories"]:
            errors.append("no repositories left: this would withdraw all of them")
    return errors


def main():
    import jsonschema
    with open(LIST, encoding="utf-8") as f:
        new = json.load(f, object_pairs_hook=no_duplicate_keys)
    with open(SCHEMA, encoding="utf-8") as f:
        jsonschema.validate(new, json.load(f))
    old = None
    if len(sys.argv) > 1:
        # the list does not exist in the revisions before it was added
        result = subprocess.run(["git", "show", f"{sys.argv[1]}:{LIST}"], capture_output=True, text=True)
        if result.returncode == 0:
            old = json.loads(result.stdout)
        elif "does not exist" not in result.stderr and "exists on disk" not in result.stderr:
            sys.exit(f"could not read the previous list: {result.stderr}")
    errors = check(new, old)
    for error in errors:
        print(f"error: {error}")
    sys.exit(bool(errors))


if __name__ == "__main__":
    main()
