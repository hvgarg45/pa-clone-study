from pipeline.clones import make_bundle_update as U


def test_classify_ships_only_new_and_changed_and_records_renames_and_removals():
    old = {"a.txt": "h1", "b.txt": "h2", "old_name.pdf": "h3", "gone.csv": "h4"}
    cur = [("a.txt", "h1"), ("b.txt", "h2x"), ("new_name.pdf", "h3"), ("c.txt", "h5")]
    c = U.classify(old, cur)
    assert c["new"] == ["c.txt"]
    assert c["changed"] == ["b.txt"]
    assert c["renamed"] == [("old_name.pdf", "new_name.pdf")]
    assert c["removed"] == ["gone.csv"]
    assert c["unchanged"] == 1


def test_old_manifest_paths_lose_the_bundle_folder_prefix(tmp_path):
    import zipfile
    z = tmp_path / "B_2026-01-01.zip"
    with zipfile.ZipFile(z, "w") as f:
        f.writestr("B_2026-01-01/MANIFEST.tsv",
                   "section\tpath\tbytes\tsha256\tdescription\n01\t01_report/x.md\t3\tabc\tlabel\n")
    assert U.old_manifest(z) == {"01_report/x.md": "abc"}
