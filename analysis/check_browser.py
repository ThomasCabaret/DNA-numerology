from playwright.sync_api import sync_playwright
from pathlib import Path
import sys
sys.stdout.reconfigure(encoding='utf-8')
with sync_playwright() as pw:
    browser=pw.chromium.launch(channel="msedge")
    page=browser.new_page(viewport={"width":1150,"height":920})
    page.on("pageerror",lambda e: print(e))
    page.goto(Path("output/explorateur.html").resolve().as_uri())
    assert page.locator("#mapping").text_content().startswith("FFLL")
    for mode in ["strict","flex"]:
        page.select_option("#mode",mode)
        page.click("#shuffle")
        print(page.locator("#title").text_content(),page.locator("#eq").text_content(),page.locator("#status").text_content())
        assert page.locator("#eq").text_content()=="333 + 333 + 333 = 999 = 999 (reste)"
        assert page.locator("#mapping").text_content()!=page.evaluate("data.code")
    page.screenshot(path="output/test.png")
    page.set_viewport_size({"width":370,"height":780})
    page.click("#real")
    assert page.evaluate("document.documentElement.scrollWidth<=370")
    assert page.locator("#mapping").text_content()==page.evaluate("data.code")
    browser.close()
