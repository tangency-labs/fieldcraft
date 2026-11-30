# File paths

Every command parameter that names a file or folder (`path` of `file.open`, `geometry.open`,
`deck.read`, the saves and exports, and so on) accepts the path as it was copied.

## What is cleaned

The text is cleaned first, as text only: what a path means never depends on what exists on the
disk.

- Surrounding whitespace, including a trailing newline, is dropped.
- One pair of matching quotes is dropped (`"..."`, `'...'`, or the curly forms a chat or a word
  processor makes), as Explorer's "Copy as path" and Finder add them.
- `~` and `~/...` (on Windows also `~\...`) mean the home folder. `~name` is not expanded.
- A `file://` link is decoded: the host is empty or `localhost`, `%XX` escapes are read as UTF-8
  (`%E4%B8%AA` is a non-ASCII character), and `/C:/...` is a Windows drive. A link to another
  machine, a malformed escape and a NUL are left as they were.
- Text that would clean to nothing is left as given, and the command refuses it as it did before.

Because nothing is looked up on the disk, a file whose name really starts or ends with a space, or
is wrapped in quotes, cannot be named this way.

## The home folder

`~` stands for the first of `USERPROFILE` and `HOME` that is set and not empty (`USERPROFILE`
first on Windows, `HOME` first elsewhere). When neither is set, and always in the browser build,
`~` is not expanded: the text stays as typed and is read as a relative path. If that read fails,
the error says that `~` was not expanded because the home folder is unknown.

## Relative paths

A relative path is read from the application's current folder, which is `/` for an app started
from the Dock on macOS. It is never searched for elsewhere. When one is not found, the error names
the folder it was read from. Give the full path.

## Folder roots

With `--automation-read-root` and `--automation-write-root` (see
[AI agents](mcp.md#confining-file-access)) the cleaned path is checked against the roots before
the disk is touched. A path outside them is refused with the same message whether or not the file
exists, so a refusal tells nothing about files beyond the roots.
