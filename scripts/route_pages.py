"""Write one static HTML page per tool route after `vite build`.

Each page is dist/index.html with its own <title>, meta description and
canonical link, so every tool has a real /tools/<name>/ URL that works on a
plain static host (no rewrite rules).
Routes and their one-sentence summaries come from web/src/routes.json, titles from the tool
table in web/src/main.ts; the script fails if they disagree.
"""
import html
import json
import os
import re
import subprocess
from pathlib import Path

from manual_html import manual_html

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / 'web/dist'
ROUTES = json.loads((ROOT / 'web/src/routes.json').read_text(encoding='utf-8'))
MAIN = (ROOT / 'web/src/main.ts').read_text(encoding='utf-8')
# Canonical URLs and the sitemap name production; staging is kept out of indexes by its
# X-Robots-Tag header (vhost), so the same release artifact serves both sites.
SITE = 'https://atomlyze.com'


def tool_title(tool: str) -> str:
    key = re.escape(tool) if re.fullmatch(r'[a-z0-9]+', tool) else f"'{re.escape(tool)}'"
    match = re.search(rf"^  {key}: {{ title: '([^']+)'", MAIN, re.M)
    if not match:
        raise SystemExit(f'No tool entry for {tool!r} in main.ts')
    return match.group(1)


def page(template: str, title: str, description: str, canonical: str) -> str:
    out, n = re.subn(r'<title>[^<]*</title>', f'<title>{html.escape(title)}</title>', template)
    out, m = re.subn(r'<meta name="description" content="[^"]*" />',
                     f'<meta name="description" content="{html.escape(description)}" />', out)
    # Link previews (Open Graph) carry the same title and description as the page.
    out, o = re.subn(r'<meta property="og:title" content="[^"]*">',
                     f'<meta property="og:title" content="{html.escape(title)}">', out)
    out, d = re.subn(r'<meta property="og:description" content="[^"]*">',
                     f'<meta property="og:description" content="{html.escape(description)}">', out)
    if n != 1 or m != 1 or o != 1 or d != 1 or '<link rel="canonical"' in template:
        raise SystemExit('Unexpected index.html head structure')
    link = f'<link rel="canonical" href="{SITE}{canonical}" />'
    return out.replace('</title>', f'</title>\n  {link}', 1)


def release_version() -> str:
    """Calendar version YYYY.MM.DD: the date, in Pakistan Standard Time, of the commit the release is built from, so
    staging and production show the version of the one archive they serve and a rebuild of the
    same commit gives the same files."""
    date = subprocess.run(['git', 'log', '-1', '--format=%cd', '--date=format-local:%Y.%m.%d'],
                          cwd=ROOT, check=True, capture_output=True, text=True,
                          env={**os.environ, 'TZ': 'Asia/Karachi'}).stdout.strip()
    if not re.fullmatch(r'\d{4}\.\d{2}\.\d{2}', date):
        raise SystemExit(f'Cannot read the commit date for the version: {date!r}')
    return date


def help_page(template: str, version: str) -> tuple[str, set[str]]:
    """The user manual as /help/ in the site's frame (no script), with the release version in
    its citation; also the set of its section anchors."""
    body, anchors = manual_html((ROOT / 'docs/USER-MANUAL.md').read_text(encoding='utf-8'))
    body = body.replace('{version}', version)
    head = re.sub(r'\s*<script[^>]*></script>', '', template.split('</head>')[0])
    head = page(head + '</head>', 'Help and user manual · Atomlyze',
                'The Atomlyze user manual: what each tool reads, its defaults and options, how '
                'results are validated, and how to cite.', '/help/').split('</head>')[0]
    header = re.search(r'<header class="site-header">.*?</header>', template, re.S)
    footer = re.search(r'<footer>.*?</footer>', template, re.S)
    if not header or not footer:
        raise SystemExit('Unexpected index.html structure for the help page')
    return (f'{head}</head>\n<body>\n  {header.group(0)}\n'
            f'  <main id="main" class="manual">{body}</main>\n'
            f'  {footer.group(0)}\n</body>\n</html>\n',
            anchors)


def not_found_page(template: str, groups: list[tuple[str, list[tuple[str, str]]]]) -> str:
    """A static 404.html with the site's header, footer and stylesheet and a list of every
    tool, so that an old or mistyped address leads on. No script runs on it; the server
    serves it with status 404 (the web server's error_page directive)."""
    head = re.sub(r'\s*<script[^>]*></script>', '', template.split('</head>')[0])
    head, n = re.subn(r'<title>[^<]*</title>', '<title>Page not found · Atomlyze</title>', head)
    head, m = re.subn(r'<meta name="description" content="[^"]*" />',
                      '<meta name="robots" content="noindex" />', head)
    head = re.sub(r'\s*<meta property="og:[^>]*>|\s*<meta name="twitter:[^>]*>', '', head)
    header = re.search(r'<header class="site-header">.*?</header>', template, re.S)
    footer = re.search(r'<footer>.*?</footer>', template, re.S)
    if n != 1 or m != 1 or not header or not footer:
        raise SystemExit('Unexpected index.html structure for the 404 page')
    tools = ''.join(
        f'<h2>{html.escape(label)}</h2><ul>'
        + ''.join(f'<li><a href="{path}">{html.escape(name)}</a></li>' for name, path in items)
        + '</ul>' for label, items in groups)
    body = ('<main id="main" class="not-found"><h1>Page not found</h1>'
            '<p>There is no page at this address. Atomlyze tools have addresses of the form '
            '<code>/tools/&lt;name&gt;/</code>; if you followed an older link, the tool you need '
            'is listed below.</p>'
            f'<nav aria-label="Tools">{tools}</nav>'
            '<p><a href="/">Go to the Atomlyze home page</a></p></main>')
    return (f'{head}</head>\n<body>\n  {header.group(0)}\n  {body}\n'
            f'  {footer.group(0)}\n</body>\n</html>\n')


def main() -> None:
    version = release_version()
    template = (DIST / 'index.html').read_text(encoding='utf-8').replace(
        '<span class="site-version">Development build</span>',
        f'<span class="site-version">Version {version}</span>')
    if f'Version {version}' not in template:
        raise SystemExit('index.html has no version placeholder in its footer')
    paths = [r['path'] for r in ROUTES]
    if len(set(paths)) != len(paths):
        raise SystemExit('Duplicate route paths')
    select = re.search(r'<select id="tool">(.*?)</select>', (ROOT / 'web/index.html').read_text(),
                       re.S)
    if not select:
        raise SystemExit('index.html has no tool list')
    tools = set(re.findall(r'<option value="([a-z0-9-]+)"', select.group(1)))
    routed = [r['tool'] for r in ROUTES]
    if len(set(routed)) != len(routed) or set(routed) != tools:
        raise SystemExit(f'Every tool needs exactly one route: {sorted(tools ^ set(routed))}')
    for route in ROUTES:
        path = route['path']
        if not re.fullmatch(r'/tools/[a-z0-9-]+/', path):
            raise SystemExit(f'Unsafe route path {path!r}')
        title = tool_title(route['tool'])
        summary = route.get('summary', '')
        if not 40 <= len(summary) <= 160 or not summary.endswith('.'):
            raise SystemExit(f'{path}: the summary must be one sentence of 40-160 characters')
        target = DIST / path.strip('/') / 'index.html'
        target.parent.mkdir(parents=True, exist_ok=True)
        # The file label lists the accepted files; the summary says what the page does.
        target.write_text(page(template, f'{title} · Atomlyze', summary, path), encoding='utf-8')
    found = re.search(r'<meta name="description" content="([^"]*)" />', template)
    if not found:
        raise SystemExit('index.html has no description')
    home = re.search(r"^const HOME_SUMMARY = '([^']+)';", MAIN, re.M)
    if not home or home.group(1) != html.unescape(found.group(1)):
        raise SystemExit('HOME_SUMMARY in main.ts differs from the description in index.html')
    root = page(template, 'Atomlyze · Computational chemistry toolkit',
                html.unescape(found.group(1)), '/')
    (DIST / 'index.html').write_text(root, encoding='utf-8')
    by_tool = {r['tool']: r['path'] for r in ROUTES}
    option = re.compile(r'<option value="([a-z0-9-]+)"[^>]*>([^<]+)</option>')
    groups = [(html.unescape(label), [(html.unescape(name), by_tool[value])
                                      for value, name in option.findall(body)])
              for label, body in re.findall(r'<optgroup label="([^"]+)">(.*?)</optgroup>',
                                            select.group(1), re.S)]
    (DIST / '404.html').write_text(not_found_page(template, groups), encoding='utf-8')
    manual, anchors = help_page(template, version)
    missing = [r['path'] for r in ROUTES if r.get('help') not in anchors]
    if missing:
        raise SystemExit(f'No manual section for the help link of {missing}')
    (DIST / 'help').mkdir(exist_ok=True)
    (DIST / 'help/index.html').write_text(manual, encoding='utf-8')
    urls = ['/'] + [r['path'] for r in ROUTES] + ['/help/']
    (DIST / 'sitemap.xml').write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + ''.join(f'  <url><loc>{SITE}{u}</loc></url>\n' for u in urls) + '</urlset>\n',
        encoding='utf-8')
    (DIST / 'robots.txt').write_text(f'User-agent: *\nAllow: /\nSitemap: {SITE}/sitemap.xml\n',
                                     encoding='utf-8')
    print(f'Wrote {len(ROUTES)} route pages, the help page and 404.html (version {version}).')


if __name__ == '__main__':
    main()
