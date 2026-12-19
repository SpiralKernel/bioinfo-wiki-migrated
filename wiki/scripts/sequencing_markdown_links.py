"""Standard-library audit of Markdown file/image links across this wiki.

Handles balanced inline destinations, reference links, heading fragments and
Obsidian wiki links; skips code, comments and external URL schemes. File links
are relative to their source document, and wiki links can resolve vault-wide.
"""
from pathlib import Path
from urllib.parse import unquote, urlsplit
import html
import re
import unicodedata


def prose(text):
    text = re.sub(r'<!--.*?-->', '', text, flags=re.S)
    text = re.sub(r'^(`{3,}|~{3,})[^\n]*\n.*?^\1\s*$', '', text, flags=re.M | re.S)
    return re.sub(r'(`+)[^`\n]*\1', '', text)


def destinations(text):
    """Yield (destination, kind), retaining parentheses inside file names."""
    for match in re.finditer(r'!?\[(?:[^\[\]\\]|\\.)*\]\(', text):
        start = match.end()
        if text[start:start+1] == '<':
            end = text.find('>', start+1)
            if end >= 0:
                yield text[start+1:end], 'markdown'
            continue
        depth = 0
        chars = []
        i = start
        while i < len(text):
            char = text[i]
            if char == '\\' and i+1 < len(text):
                chars.append(text[i+1]); i += 2; continue
            if char == ')' and depth == 0:
                break
            if char.isspace() and depth == 0:
                break  # Optional quoted title follows the destination.
            depth += (char == '(')-(char == ')')
            chars.append(char); i += 1
        yield ''.join(chars), 'markdown'
    definitions = {m[1].casefold(): m[2].strip('<>') for m in re.finditer(
        r'^ {0,3}\[([^\]]+)\]:\s*(<[^>]+>|\S+)', text, re.M)}
    for match in re.finditer(r'!?\[([^\]\n]+)\]\[([^\]\n]*)\]', text):
        if match.start() and text[match.start()-1] == '[':
            continue
        key = (match[2] or match[1]).casefold()
        yield definitions.get(key, 'missing-reference:'+key), 'reference'
    for key, dest in definitions.items():
        yield dest, 'reference-definition'
    for match in re.finditer(r'(?<!!)\[([^\]\n]+)\](?![\[(:])', text):
        if match[1].casefold() in definitions:
            yield definitions[match[1].casefold()], 'reference-shortcut'
    for match in re.finditer(r'!?\[\[([^\]]+)\]\]', text):
        yield match[1].split('|', 1)[0], 'wiki'
    for match in re.finditer(r'<(?:a|img)\b[^>]*\b(?:href|src)=[\'"]([^\'"]+)', text, re.I):
        yield match[1], 'html'


def anchors(text):
    found = set(re.findall(r'\b(?:id|name)=[\'"]([^\'"]+)', text))
    duplicates = {}
    for match in re.finditer(r'^ {0,3}#{1,6}\s+(.+?)\s*#*$', text, re.M):
        title = re.sub(r'\[([^\]]+)\]\([^)]*\)', r'\1', match[1])
        title = re.sub(r'<[^>]+>|[*_`]', '', title).strip()
        found.add(title)  # Obsidian accepts literal heading fragments.
        slug = ''.join(c for c in html.unescape(title).lower()
                       if c in '- ' or unicodedata.category(c)[0] in 'LNM').replace(' ', '-')
        n = duplicates.get(slug, 0)
        found.add(slug+(f'-{n}' if n else ''))
        duplicates[slug] = n+1
    found.update('^'+m[1] for m in re.finditer(r'\s\^([\w-]+)\s*$', text, re.M))
    return found


def audit_markdown_links(root):
    root = Path(root).resolve()
    files = sorted(root.rglob('*.md'))
    content = {p: prose(p.read_text(encoding='utf-8')) for p in files}
    checks = []
    broken = []
    for source, text in content.items():
        for raw, kind in destinations(text):
            raw = html.unescape(raw)
            if raw.startswith('missing-reference:'):
                broken.append(dict(source=str(source.relative_to(root)), target=raw, reason='undefined reference'))
                continue
            url = urlsplit(raw)
            if url.scheme or url.netloc:
                continue
            path, fragment = unquote(url.path), unquote(url.fragment)
            if not path:
                target = source
            elif path.startswith('/'):
                target = root/path.lstrip('/')
            else:
                target = (source.parent/path).resolve()
            if kind == 'wiki' and not target.exists():
                name = path if Path(path).suffix else path+'.md'
                candidates = [p for p in files if p.name == name or str(p.relative_to(root)) == name]
                if len(candidates) == 1:
                    target = candidates[0]
            exists = target.exists()
            fragment_valid = not fragment or target.suffix.lower() != '.md' or (
                fragment in anchors(content.get(target, '')) if exists else False)
            check = dict(source=str(source.relative_to(root)), target=raw, kind=kind,
                         exists=exists, fragment_valid=fragment_valid)
            checks.append(check)
            if not exists or not fragment_valid:
                broken.append(check)
    return dict(markdown_files=len(files), internal_link_count=len(checks),
                broken_links=broken, checks=checks)
