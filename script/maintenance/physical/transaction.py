"""No-overwrite moves and restartable undo. Only act inside a vetted project."""
import csv
import hashlib
import json
import os
from pathlib import Path
import stat
import sys


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def present(p):
    return os.path.lexists(str(p))


def checked(root, name, create=False):
    """Reject unsafe paths and any symlinked or non-directory parent."""
    parts = name.split("/")
    require(not any(x in ("", ".", "..", ".git") for x in parts) and
            not any(c in name for c in "\\:\x00\r\n"), "Invalid relative path "+name)
    p = root
    for part in parts[:-1]:
        p = p / part
        if not present(p):
            if not create:
                continue
            p.mkdir()
        info = p.lstat()
        require(stat.S_ISDIR(info.st_mode) and not getattr(info,"st_file_attributes",0)&0x400,
                "Unsafe parent "+str(p))
    return root / name


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024*1024), b""):
            h.update(b)
    return h.hexdigest()


def tag(p):
    s = p.lstat()
    result = [s.st_dev, s.st_ino, s.st_mode]
    if stat.S_ISREG(s.st_mode):
        result += [s.st_size, s.st_mtime_ns, digest(p)]
    elif stat.S_ISLNK(s.st_mode):
        result += [os.readlink(str(p))]
    else:
        require(stat.S_ISDIR(s.st_mode), "Expected file or directory "+str(p))
    return result


def check(p, expected):
    require(present(p) and tag(p)==expected, "Missing or modified object "+str(p))


def write_json(path, data):
    import tempfile
    require(not path.is_symlink(), "Unsafe state path "+str(path))
    with tempfile.NamedTemporaryFile(mode="w", dir=str(path.parent), delete=False) as f:
        json.dump(data, f, sort_keys=True)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, str(path))  # only the project's private state file


def read_json(p):
    require(stat.S_ISREG(p.lstat().st_mode), "Unsafe manifest "+str(p))
    return json.loads(p.read_text(encoding="utf-8"))


def table(p, header, rows):
    with p.open("x",encoding="utf-8",newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def read_table(p):
    require(stat.S_ISREG(p.lstat().st_mode), "Unsafe table "+str(p))
    with p.open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)


def rename_exclusive(src, dst):
    """Whole-tree rename. Never fall back to replacement or a recursive copy."""
    if os.name=="nt":  # fixture tests only
        os.rename(str(src), str(dst))
        return
    import ctypes
    libc = ctypes.CDLL(None, use_errno=True)
    require(sys.platform.startswith("linux") and hasattr(libc, "renameat2"),
            "This filesystem needs Linux renameat2 for parking. Use the normal cleanup.")
    if libc.renameat2(-100, os.fsencode(src), -100, os.fsencode(dst), 1):
        e = ctypes.get_errno()
        raise OSError(e, os.strerror(e), str(dst))


def same_regular(a,b):
    return (present(a) and present(b) and stat.S_ISREG(a.lstat().st_mode)
            and stat.S_ISREG(b.lstat().st_mode) and os.path.samefile(str(a),str(b)))


def relocate(src, dst, identity):
    check(src,identity)
    require(not present(dst), "Target occupied "+str(dst))
    if stat.S_ISDIR(identity[2]):
        rename_exclusive(src,dst)
    else:
        # A link is exclusive even on clusters without renameat2 for files.
        # Only unlink the old name once the exact same inode is verified.
        require(stat.S_ISREG(identity[2]), "Not a regular file "+str(src))
        os.link(str(src),str(dst),follow_symlinks=False)
        check(dst,identity)
        require(same_regular(src,dst), "File changed while moving "+str(src))
        src.unlink()
    check(dst,identity)


def read_link(p):
    return os.readlink(str(p)) if p.is_symlink() else None


def relink(p, before, after):
    """Change only the precise navigation link in the plan, never its target."""
    if before is not None:
        require(read_link(p)==before,"Unexpected link "+str(p))
        p.unlink()
    if after is not None:
        require(not present(p),"Occupied path "+str(p))
        os.symlink(after,str(p))


def validate(root, plan, new):
    for m in plan["moves"]:
        src = checked(root,m["src"])
        dst = checked(root,m["dst"])
        if new:
            check(dst,m["id"])
            require(not present(src),"Old location reused "+str(src))
        else:
            check(src,m["id"])
            if m["dst"] not in plan["links"]:
                require(not present(dst),"Occupied target "+str(dst))
    for name,link in plan["links"].items():
        p = checked(root,name)
        if new and link["after"] is None:
            continue
        expected = link["after"] if new else link["before"]
        require(read_link(p)==expected and p.exists(),"Missing or changed view "+name)


def record(folder,op,idx):
    with (folder/"journal.csv").open("a",newline="") as f:
        csv.writer(f).writerow([op,idx])
        f.flush()
        os.fsync(f.fileno())


def forward(root, plan, folder):
    validate(root,plan,False)
    for name,l in plan["links"].items():
        check(checked(root,name),l["id"])
    for m in plan["moves"]:
        checked(root,m["dst"],True)
    for name,l in plan["links"].items():
        record(folder,"detach",name)
        relink(checked(root,name),l["before"],None)
    for m in plan["moves"]:
        record(folder,"move",m["src"])
        relocate(checked(root,m["src"]),checked(root,m["dst"]),m["id"])
    for name,l in plan["links"].items():
        if l["after"] is not None:
            record(folder,"retarget",name)
            relink(checked(root,name),None,l["after"])
    validate(root,plan,True)
    record(folder,"verified","all")


def reverse(root, plan, folder):
    """Infer completed operations by identity. Resume after partial moves in either direction."""
    # Precheck the entire inverse before touching even one name.
    for m in plan["moves"]:
        src,dst = checked(root,m["src"]),checked(root,m["dst"])
        if present(src):
            check(src,m["id"])
            if present(dst):
                link = plan["links"].get(m["dst"])
                require((link and read_link(dst)==link["before"]) or same_regular(src,dst),
                        "Unexpected secondary copy "+str(dst))
        else:
            check(dst,m["id"])
    consumed = {m["dst"] for m in plan["moves"]}
    for name,l in plan["links"].items():
        p = checked(root,name)
        if name not in consumed and present(p):
            require(p.is_symlink() and read_link(p) in (l["before"],l["after"]),
                    "Modified navigation path "+name)
    for name,l in plan["links"].items():
        p = checked(root,name)
        if l["after"] is not None and read_link(p)==l["after"]:
            relink(p,l["after"],None)
    for m in reversed(plan["moves"]):
        src,dst = checked(root,m["src"]),checked(root,m["dst"])
        if not present(src):
            record(folder,"restore",m["src"])
            relocate(dst,src,m["id"])
        elif same_regular(src,dst):
            check(src,m["id"])
            dst.unlink()  # interrupted exclusive file move, source still verified
    for name,l in plan["links"].items():
        p = checked(root,name)
        if not present(p):
            relink(p,None,l["before"])
    validate(root,plan,False)
    record(folder,"restored","all")
