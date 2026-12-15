#!/usr/bin/env python3
"""Browser step of the Octet backend (started by octet_draw.py; needs Playwright and Chrome or Chromium).

  python octet_run.py JOB.json
  python octet_run.py --serve BROWSER      (one job file per line on stdin, one status line each on stdout)

Reads the job that octet_draw.py wrote, starts one headless browser for the whole job (with --serve, one for every
job of the session), opens the adapter page,
draws the figure (adapter.ts drawFigure), writes figure.cdxml (Octet's CDXML writer alone, for ChemDraw)
and figure.svg, reads figure.cdxml in a fresh page with Octet's CDXML reader alone, renders figure.png (at the job's dpi, true size, on white) and
figure_small.png (small_dpi), and writes report.json and reload.json into the job's output directory.  Prints one JSON line with
the status and the time of each stage.  Uses only the standard library and Playwright, so it can run on another
machine that sees the same paths (octet_draw.py --browser-cmd).
"""
import json
import math
import os
import re
import sys
import tempfile
import time
from pathlib import Path

import chemdraw_compat                    # same directory: figure.cdxml for ChemDraw

# multiplies every browser wait (start, page load, screenshot); a slow machine such as a CI runner sets it higher
WAIT_SCALE = float(os.environ.get('OCTET_DRAW_TIMEOUT_SCALE') or 1)


def canonical(cdxml):
    """The XML of a CDXML text without its prolog, in canonical form."""
    import xml.etree.ElementTree as ET
    return ET.canonicalize(cdxml[cdxml.find('<CDXML'):], strip_text=True)


def launch(pw, browser='auto', timeout=30000):
    timeout *= WAIT_SCALE
    """System Chrome, else Playwright's Chromium, else the executable at `browser`."""
    # --disable-lcd-text: gray antialiasing; LCD (sub-pixel) text would put orange and blue fringes on black glyphs
    args = ['--no-sandbox', '--disable-dev-shm-usage', '--disable-lcd-text']
    errors = []
    if browser in ('auto', 'chrome'):
        try:
            return pw.chromium.launch(channel='chrome', headless=True, args=args, timeout=timeout)
        except Exception as e:      # no system Chrome
            errors.append('chrome: %s' % str(e).splitlines()[0])
    if browser in ('auto', 'chromium'):
        try:
            return pw.chromium.launch(headless=True, args=args, timeout=timeout)
        except Exception as e:
            errors.append('chromium: %s' % str(e).splitlines()[0])
    if browser not in ('auto', 'chrome', 'chromium'):
        return pw.chromium.launch(executable_path=browser, headless=True, args=args, timeout=timeout)
    raise RuntimeError('no browser could be started (%s); install Google Chrome or run "playwright install chromium"' % '; '.join(errors))


MAX_PX = 12000


def fit_svg(svg, column):
    """Reduce the print viewport only. The viewBox, CDXML and check geometry stay at drawing scale."""
    if not column:
        return svg
    target, limit = column
    size = re.search(r'width="([\d.]+)pt" height="([\d.]+)pt"', svg)
    w, h = map(float, size.groups())
    if w <= target or limit <= target:
        return svg
    # A single indivisible panel can exceed the limit. Keep its labels readable.
    width = max(target, math.ceil(100 * w * target / limit) / 100)
    attrs = f'width="{width:.2f}pt" height="{h * width / w:.6f}pt" data-native-width="{size[1]}pt"'
    return svg[:size.start()] + attrs + svg[size.end():]


def png(browser, svg, dpi, width=None):
    """The SVG on an opaque white page at `dpi` of its size in pt (or `width` px wide); long side at most MAX_PX."""
    m = re.search(r'viewBox="\s*([-\d.eE]+)[ ,]+([-\d.eE]+)[ ,]+([\d.eE]+)[ ,]+([\d.eE]+)\s*"', svg)
    vw, vh = float(m.group(3)), float(m.group(4))
    print_width = float(re.search(r'<svg[^>]*?\bwidth="([\d.]+)pt"', svg)[1])
    w = min(float(width) if width else print_width * dpi / 72.0, MAX_PX, MAX_PX * vw / vh)
    h = vh * w / vw
    page = browser.new_page(viewport={'width': int(math.ceil(w)) + 2, 'height': int(math.ceil(h)) + 2}, device_scale_factor=1)
    try:
        sized = svg.replace('<svg ', '<svg style="width:%.2fpx;height:%.2fpx;display:block" ' % (w, h), 1)
        page.set_content('<!doctype html><meta charset="utf-8"><body style="margin:0;background:#fff">'
                         '<div style="width:%.2fpx;height:%.2fpx;background:#fff">%s</div>' % (w, h, sized))
        page.evaluate('document.fonts.ready')
        return page.screenshot(clip={'x': 0, 'y': 0, 'width': w, 'height': h}, omit_background=False,
                               timeout=30000 * WAIT_SCALE)
    finally:
        page.close()


def check_environment(html):
    """One empty adapter page, the same browser launcher and font test as a real drawing."""
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        return {'ok': False, 'problems': ['browser Python: install Playwright here: python -m pip install playwright; '
                                        'install its browser: python -m playwright install chromium']}
    with tempfile.TemporaryDirectory(prefix='octet-chrome-') as scratch:
        old = os.environ.get('XDG_CONFIG_HOME')
        os.environ['XDG_CONFIG_HOME'] = scratch
        try:
            with sync_playwright() as pw:
                try:
                    browser = launch(pw, timeout=30000)
                except Exception as exc:
                    return {'ok': False, 'problems': ['browser: install Google Chrome or run python -m playwright install chromium '
                                                    'in the browser Python environment (%s)' % (str(exc).strip().splitlines() or [type(exc).__name__])[0][:200]]}
                try:
                    page = browser.new_page(viewport={'width': 160, 'height': 100})
                    page.goto(Path(html).resolve().as_uri(), timeout=8000 * WAIT_SCALE)
                    page.wait_for_function('typeof window.checkEnvironment === "function"', timeout=5000 * WAIT_SCALE)
                    font = page.evaluate('checkEnvironment()')
                    good = font.get('ok', False)
                    return {'ok': bool(good), 'browser': browser.version, 'font_check': font,
                            'problems': [] if good else ['font widths: install Arial or Liberation Sans on the browser machine '
                                                        '(Debian/Ubuntu: apt-get install fonts-liberation)']}
                finally:
                    browser.close()
        finally:
            if old is None:
                os.environ.pop('XDG_CONFIG_HOME', None)
            else:
                os.environ['XDG_CONFIG_HOME'] = old


def _playwright():
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        raise RuntimeError('Playwright is not installed here: "pip install playwright" (and Google Chrome, or "playwright install '
                           'chromium"), or run the browser step on a machine that has it with --browser-cmd "ssh HOST /path/to/python"')
    return sync_playwright


def run_job(job_path, browser=None, started=None):
    """Draw one job; with browser, in that running browser (started: the seconds it took to start, for the first job)."""
    t0 = time.perf_counter()
    job = json.loads(Path(job_path).read_text(encoding='utf-8'))
    if browser is not None:
        T = {'browser_start': started} if started else {}
        return _finish(job, t0, T, *_draw_in(browser, job, T))
    sync_playwright = _playwright()
    T = {}
    with tempfile.TemporaryDirectory(prefix='octet-chrome-') as scratch:
        os.environ['XDG_CONFIG_HOME'] = scratch
        with sync_playwright() as pw:
            t = time.perf_counter()
            browser = launch(pw, job.get('browser', 'auto'))
            T['browser_start'] = time.perf_counter() - t
            try:
                drawn = _draw_in(browser, job, T)
            finally:
                browser.close()
    return _finish(job, t0, T, *drawn)


def _adapter_page(browser, html, entry, errors):
    """Retry one timed-out page load before running any drawing or file operation."""
    from playwright.sync_api import TimeoutError as PageTimeout
    for attempt in range(2):
        page = browser.new_page(viewport={'width': 1600, 'height': 900})
        try:
            page.on('pageerror', lambda e: errors.append(str(e)))
            if entry != 'readCdxml':
                page.on('console', lambda m: errors.append('console: ' + m.text) if m.type == 'error' else None)
            page.goto(html.as_uri(), timeout=30000 * WAIT_SCALE)
            page.wait_for_function('() => typeof window.%s === "function"' % entry, timeout=60000 * WAIT_SCALE)
            return page
        except BaseException as exc:
            page.close()
            if attempt or errors or not isinstance(exc, PageTimeout):
                raise


def _draw_in(browser, job, T):
    """The drawing of one job in a running browser: (page result, the figure.cdxml read back, page errors, compat error,
    browser version)."""
    out = Path(job['out_dir'])
    html = Path(job['html'])
    errors, fresh_errors = [], []
    t = time.perf_counter()
    page = _adapter_page(browser, html, 'drawFigure', errors)
    try:
        T['page_load'] = time.perf_counter() - t
        t = time.perf_counter()
        res = page.evaluate('async j => await drawFigure(j)', job['page'])
        T['draw'] = time.perf_counter() - t
    finally:
        page.close()
    shown, compat_error = _chemdraw(res, job['page'])
    res['svg'] = fit_svg(res['svg'], job.get('column'))
    (out / 'figure.cdxml').write_text(shown, encoding='utf-8')
    (out / 'figure.svg').write_text(res['svg'], encoding='utf-8')
    # the .cdxml file, read in a fresh page with Octet's CDXML reader alone, is what reload.json gives as "cdxml_only"
    t = time.perf_counter()
    fresh = _adapter_page(browser, html, 'readCdxml', fresh_errors)
    try:
        meta = res.get('meta') or {}
        cdxml_file = fresh.evaluate('async q => await readCdxml(q.text, q.refs, q.numbers, q.ids, q.roles)',
                                    {'text': chemdraw_compat.restore((out / 'figure.cdxml').read_text(encoding='utf-8')), 'refs': meta.get('refs', []),
                                     'numbers': meta.get('numbers', []), 'ids': meta.get('curvedIds', []),
                                     'roles': meta.get('captionRoles', [])})
    finally:
        fresh.close()
    T['read_cdxml'] = time.perf_counter() - t
    _pngs(browser, job, res['svg'], T)
    return res, cdxml_file, errors + fresh_errors, compat_error, browser.version


def _chemdraw(res, page_job):
    """The ChemDraw file: Octet's own CDXML writer (toCdxml), without Octet's JSON layer, adapted to how ChemDraw reads
    it (chemdraw_compat.py); the read-back sees Octet's own document again, with the marks where the figure draws them.
    (text, the error that kept Octet's own file or None)."""
    try:
        args = (res['cdxml'], res['svg'], res['report'], (res.get('meta') or {}).get('refs', []), page_job.get('chemdraw'))
        shown = chemdraw_compat.adapt(*args)
        if canonical(chemdraw_compat.restore(shown)) != canonical(chemdraw_compat.adapt(*args, marks_only=True)):
            raise ValueError('the adapted file does not restore to the written one')
        return shown, None
    except Exception as e:                        # keep Octet's own file
        return res['cdxml'], '%s: %s' % (type(e).__name__, e)


def _pngs(browser, job, svg, T):
    """figure.png (and figure_small.png with small_dpi) of the figure's SVG, into the job's out_dir."""
    out = Path(job['out_dir'])
    t = time.perf_counter()
    (out / 'figure.png').write_bytes(png(browser, svg, job['dpi'], job.get('png_width')))
    T['png'] = time.perf_counter() - t
    if job.get('small_dpi'):
        t = time.perf_counter()
        (out / 'figure_small.png').write_bytes(png(browser, svg, job['small_dpi']))
        T['preview_png'] = time.perf_counter() - t


def _finish(job, t0, T, res, cdxml_file, page_errors, compat_error, version):
    out = Path(job['out_dir'])
    report = res['report']
    report['reload']['cdxml_file_lost'] = cdxml_file.get('lost')
    if compat_error:
        report['reload']['chemdraw_compat_error'] = compat_error
    res['reload']['cdxml_only'] = cdxml_file
    report['page_errors'] = page_errors
    report['browser'] = version
    tm = {k: round(v, 3) for k, v in T.items()}
    tm.update({'page_' + k: round(v / 1000.0, 3) for k, v in report.pop('timings_ms', {}).items()})
    tm['runner_s'] = round(time.perf_counter() - t0, 3)
    report['timings_s'] = tm
    files = {'cdxml': 'figure.cdxml', 'svg': 'figure.svg', 'png': 'figure.png'}      # (the PNGs of a candidate are made
    if job.get('small_dpi'):                                                           # when it is kept)
        files['preview'] = 'figure_small.png'
    report['files'] = files
    (out / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding='utf-8')
    (out / 'reload.json').write_text(json.dumps(res['reload'], ensure_ascii=False, indent=1), encoding='utf-8')
    status = {'ok': True, 'problems': len(report.get('problems', [])), 'page_errors': len(report['page_errors']), 'runner_s': tm['runner_s'], 'timings_s': tm}
    return status


def score_jobs(browser, req):
    """Return polygon coordinates and text metrics, without rendering or exporting a figure."""
    t0 = time.perf_counter()
    errors = []
    page = _adapter_page(browser, Path(req['html']), 'measureLayouts', errors)
    try:
        results = page.evaluate('js => measureLayouts(js)', req['jobs'])
    finally:
        page.close()
    out = []
    for res in results:
        if 'geometry' not in res or any(key in res for key in ('svg', 'cdxml', 'oct')):
            raise ValueError('layout measurement returned a drawing')
        report = res['report']
        report['page_errors'] = list(errors)
        report['browser'] = browser.version
        report['timings_s'] = {'page_' + k: round(v / 1000.0, 3) for k, v in report.pop('timings_ms', {}).items()}
        out.append({'geometry': res['geometry'], 'report': report, 'reload': res['reload'], 'prepared': res['prepared']})
    Path(req['out']).write_text(json.dumps(out, ensure_ascii=False), encoding='utf-8')
    return {'ok': True, 'drawn': len(out), 'runner_s': round(time.perf_counter() - t0, 3)}


def serve(browser_name):
    """One browser for a session of jobs: each line of stdin is a request, answered by one JSON line on stdout.
    {"job": JOB.json} draws a job (run_job). {"score": SCORE.json} draws several page jobs to be checked only (score_jobs).  A failed request answers {"ok": false, "error": ...} and the session goes on;
    stdin closed ends it."""
    sync_playwright = _playwright()
    with tempfile.TemporaryDirectory(prefix='octet-chrome-') as scratch:
        os.environ['XDG_CONFIG_HOME'] = scratch
        with sync_playwright() as pw:
            t = time.perf_counter()
            browser = launch(pw, browser_name)
            started = time.perf_counter() - t
            try:
                for line in sys.stdin:
                    if not line.strip():
                        continue
                    try:
                        req = json.loads(line)
                        if 'score' in req:
                            st = score_jobs(browser, json.loads(Path(req['score']).read_text(encoding='utf-8')))
                        else:
                            st = run_job(req['job'], browser, started)
                            started = None
                    except Exception as e:
                        msg = str(e).strip()
                        st = {'ok': False, 'error': msg.splitlines()[0] if msg else repr(e)}
                    sys.stdout.write(json.dumps(st) + '\n')
                    sys.stdout.flush()
            finally:
                browser.close()


if __name__ == '__main__':
    if sys.argv[1] == '--serve':
        serve(sys.argv[2] if len(sys.argv) > 2 else 'auto')
        sys.exit(0)
    try:
        st = check_environment(sys.argv[2]) if sys.argv[1] == '--check-env' else run_job(sys.argv[1])
    except Exception as e:          # the page's own error message arrives here
        print('octet_run.py: %s' % str(e).strip().splitlines()[0] if str(e).strip() else repr(e), file=sys.stderr)
        sys.exit(2)
    print(json.dumps(st))
