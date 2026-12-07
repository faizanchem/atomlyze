"""The user manual as the body of the site's Help page.

A small converter for the Markdown the manual uses: ATX headings (with GitHub-style anchor
ids, so the manual's own contents links work on GitHub and on the site), paragraphs, bullet
and numbered lists (one level), pipe tables, fenced code blocks, and inline code, bold,
italics and links. Anything else is refused, so a new construct in the manual fails the
build instead of rendering wrongly.
"""

import html
import re

_INLINE = re.compile(r"`([^`]+)`|\*\*([^*]+)\*\*|\*([^*\s][^*]*)\*|\[([^\]]+)\]\(([^)\s]+)\)")


def slug(heading: str) -> str:
    """GitHub's heading anchor: lower case, punctuation removed, spaces to hyphens."""
    text = re.sub(r"[^\w\- ]", "", heading.lower())
    return text.replace(" ", "-")


def typeset(text: str) -> str:
    """Typographic quotes in prose (never in code): ’ for apostrophes, “ ” for double quotes."""
    text = text.replace("'", "’")
    parts = text.split('"')
    if len(parts) % 2 == 0:
        raise ValueError(f"Unbalanced double quotes in the manual: {text[:60]}")
    return "".join(p + ("“" if i % 2 == 0 else "”") if i < len(parts) - 1 else p
                   for i, p in enumerate(parts))


def inline(text: str) -> str:
    out, position = [], 0
    for match in _INLINE.finditer(text):
        out.append(html.escape(typeset(text[position:match.start()]), quote=False))
        code, bold, italic, label, target = match.groups()
        if code is not None:
            out.append(f"<code>{html.escape(code, quote=False)}</code>")
        elif bold is not None:
            out.append(f"<strong>{inline(bold)}</strong>")
        elif italic is not None:
            out.append(f"<em>{inline(italic)}</em>")
        else:
            if not re.fullmatch(r"#[a-z0-9-]+|https://[^\s\"<>]+|mailto:[^\s\"<>]+", target):
                raise ValueError(f"Unsupported link target in the manual: {target}")
            out.append(f'<a href="{html.escape(target)}">{inline(label)}</a>')
        position = match.end()
    out.append(html.escape(typeset(text[position:]), quote=False))
    return "".join(out)


def manual_html(markdown: str) -> tuple[str, set[str]]:
    """The manual as HTML and the set of its heading anchors."""
    blocks = re.split(r"\n\s*\n", markdown.strip("\n"))
    out: list[str] = []
    anchors: set[str] = set()
    for block in blocks:
        lines = block.split("\n")
        first = lines[0]
        if heading := re.fullmatch(r"(#{1,4}) (.+)", first):
            if len(lines) != 1:
                raise ValueError(f"Heading followed directly by text: {first}")
            level, text = len(heading.group(1)), heading.group(2)
            anchor = slug(text)
            if anchor in anchors:
                raise ValueError(f"Two headings give the anchor {anchor}")
            anchors.add(anchor)
            out.append(f'<h{level} id="{anchor}">{inline(text)}</h{level}>')
        elif first == "```" and lines[-1] == "```" and len(lines) > 2:
            code = html.escape("\n".join(lines[1:-1]), quote=False)
            out.append(f"<pre><code>{code}</code></pre>")
        elif all(re.match(r"\|.*\|$", line) for line in lines):
            if len(lines) < 2 or not re.fullmatch(r"\|( *-+ *\|)+", lines[1].replace(":", "-")):
                raise ValueError(f"Malformed table: {first}")
            cells = [[c.strip() for c in line.strip("|").split("|")] for line in lines]
            head = "".join(f"<th scope=\"col\">{inline(c)}</th>" for c in cells[0])
            rows = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in row) + "</tr>"
                           for row in cells[2:])
            out.append(f'<div class="table-scroll"><table><thead><tr>{head}</tr></thead>'
                       f"<tbody>{rows}</tbody></table></div>")
        elif all(re.match(r"(- |\d+\. |  +\S)", line) for line in lines):
            ordered = bool(re.match(r"\d+\. ", first))
            items: list[str] = []
            for line in lines:
                if re.match(r"- |\d+\. ", line):
                    items.append(re.sub(r"^(- |\d+\. )", "", line))
                elif items:
                    items[-1] += " " + line.strip()      # a wrapped list item
            if any(re.match(r"\s+(- |\d+\. )", line) for line in lines):
                raise ValueError(f"Nested lists are not supported: {first}")
            tag = "ol" if ordered else "ul"
            out.append(f"<{tag}>" + "".join(f"<li>{inline(i)}</li>" for i in items) + f"</{tag}>")
        elif first.startswith(("#", "|", "```", ">", "<")):
            raise ValueError(f"Unsupported Markdown block in the manual: {first[:60]}")
        else:
            out.append(f"<p>{inline(' '.join(line.strip() for line in lines))}</p>")
    return "\n".join(out), anchors
