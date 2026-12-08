"""Smoke-test a built or published laboratory with a headless Chromium browser."""

import argparse
import json
import re

from playwright.sync_api import expect, sync_playwright


def check(url, channel):
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(channel=channel)
        page = browser.new_page(viewport={"width": 1440, "height": 920})
        errors = []
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.goto(url)
        expect(page.get_by_role("heading", name="Morphological Quantum Decoders")).to_be_visible()
        page.get_by_role("button", name="Animate fields").click()
        expect(page.get_by_role("button", name="Pause fields")).to_be_visible()
        page.get_by_role("button", name="Pause fields").click()
        page.get_by_role("link", name="Launch laboratory").click()
        page.get_by_role("button", name="Load two-fault witness").click()
        expect(page.get_by_role("status")).to_contain_text("Logical failure · Exact matching — Success")
        page.get_by_role("button", name="Step", exact=True).click()
        expect(page.get_by_role("slider")).to_have_value("1")
        page.get_by_role("button", name="Play", exact=True).click()
        expect(page.get_by_role("button", name="Pause", exact=True)).to_be_visible()
        page.get_by_role("button", name="Pause", exact=True).click()
        page.get_by_role("button", name="Reset", exact=True).click()
        expect(page.get_by_role("slider")).to_have_value("0")
        with page.expect_download() as event:
            page.get_by_role("button", name="Export trial JSON").click()
        payload = json.loads(event.value.path().read_text(encoding="utf-8"))
        assert "educationalErrorLayer" not in payload and payload["case"] == "witness"
        page.get_by_role("button", name="Show educational faults").click()
        with page.expect_download() as event:
            page.get_by_role("button", name="Export trial JSON").click()
        payload = json.loads(event.value.path().read_text(encoding="utf-8"))
        assert sum(payload["educationalErrorLayer"]) == 2
        page.get_by_label("Geometry").select_option("planar")
        expect(page.locator("#decoder")).to_have_value("mwpm")
        page.get_by_label("Data error (%)").fill("0")
        page.get_by_role("button", name="Generate & decode").click()
        expect(page.get_by_role("status")).to_contain_text("Exact matching — Success")
        page.get_by_role("link", name="Atlas", exact=True).click()
        page.get_by_role("button", name="Feed 0.02, kill 0.056").click()
        expect(page.get_by_role("heading", name="F 0.020 · k 0.056")).to_be_visible()
        page.get_by_role("button", name="Logical failure", exact=True).click()
        expect(page.get_by_role("button", name="Logical failure", exact=True)).to_have_attribute("aria-pressed", "true")
        page.get_by_role("link", name="Benchmarks", exact=True).click()
        page.get_by_label("Study").select_option("runtime")
        expect(page.get_by_text("Paired slowdown", exact=True)).to_be_visible()
        expect(page.get_by_role("row", name=re.compile(r"Diffusion \+ MWPM.*\d+\.\d+×"))).to_be_visible()
        for link, title in (("Decoders","Decoder library"),("Research","Research notes"),("Docs","Documentation")):
            page.get_by_role("link", name=link, exact=True).click()
            expect(page.get_by_role("heading", name=title, exact=True)).to_be_visible()
        page.get_by_role("link", name="Research", exact=True).click()
        page.get_by_role("link", name="Inspect all twenty winding failures").click()
        expect(page.get_by_role("heading", name="Exact failure explorer")).to_be_visible()
        page.get_by_label("Archived case").select_option("1")
        expect(page.get_by_text("Odd winding",exact=True)).to_be_visible()
        page.get_by_role("link",name="Replay certified recovery").click()
        expect(page.get_by_role("status")).to_contain_text("Certified tagged wave — Success")
        expect(page.get_by_role("status")).to_contain_text("Diffusion + matching — Logical failure")
        page.get_by_role("button",name="Step",exact=True).click()
        page.get_by_role("combobox",name="View",exact=True).select_option("spacetime")
        expect(page.get_by_text(re.compile(r"Tagged wave · tick"))).to_be_visible()
        page.get_by_role("link",name="Research",exact=True).click()
        page.get_by_role("link",name="Compare the matched excitation fields").click()
        expect(page.get_by_role("heading",name="Syndrome-conditioned atlas")).to_be_visible()
        page.get_by_label("Matched settings").select_option("7")
        expect(page.get_by_role("heading",name="Nonlinear excitation")).to_be_visible()
        page.get_by_role("link",name="Research",exact=True).click()
        pending = []
        def hold_case(route):
            pending.append(route)

        page.route("**/v03_detectors/circuit_case.json", hold_case)
        with page.expect_request("**/v03_detectors/circuit_case.json"):
            page.get_by_role("link",name="Explore a Stim detector trajectory").click()
        expect(page.get_by_role("heading",name="Detector spacetime")).to_be_visible()
        fallback_toggle = page.get_by_role("button",name="Fallback edges shown")
        expect(fallback_toggle).to_be_disabled()
        assert len(pending) == 1
        pending[0].continue_()
        fallback_toggle.click()
        expect(page.get_by_role("button",name="Fallback edges hidden")).to_be_visible()
        page.get_by_role("link", name="Research", exact=True).click()
        page.get_by_role("link", name=re.compile("Reliability and risk versus coverage")).click()
        expect(page.get_by_text(re.compile(r"6,144 paired physical trials"))).to_be_visible()
        expect(page.get_by_role("row", name=re.compile(r"Nonlinear field.*826.*39,094"))).to_be_visible()
        page.get_by_label("Commit probability").select_option("0.93")
        expect(page.get_by_role("row", name=re.compile(r"Nonlinear field.*728.*43,978"))).to_be_visible()
        with page.expect_download() as event:
            page.get_by_role("link", name="Download risk and workload").click()
        assert "threshold" in event.value.path().read_text(encoding="utf-8").splitlines()[0]
        page.get_by_role("link", name="Inspect the fields").click()
        expect(page.locator("#path-status")).to_contain_text("Step 12")
        page.get_by_role("combobox", name="Field", exact=True).select_option("inhibition")
        page.get_by_role("button", name="Play fields").click()
        page.get_by_role("button", name="Pause fields").click()
        page.get_by_text("Model equations and parameters", exact=True).click()
        expect(page.locator("main math")).to_be_visible()
        page.set_viewport_size({"width":390,"height":844})
        for route, title in (("confidence", "Recovery confidence"), ("pathways", "Competing pathways"),
                             ("streaming", "Causal spacetime")):
            page.goto(url.rstrip("/")+"/#"+route)
            expect(page.get_by_role("heading", name=title, exact=True)).to_be_visible()
            assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth")
        page.get_by_role("combobox", name="Decision delay").select_option("1")
        expect(page.locator("#stream-status")).to_contain_text("Committed row")
        page.get_by_role("slider", name="Acquisition step").press("End")
        expect(page.locator("#stream-status")).to_contain_text("Perfect terminal readout")
        expect(page.locator("#stream-status")).to_contain_text("Final logical prediction")
        page.get_by_role("link", name="Research", exact=True).click()
        page.get_by_role("link", name=re.compile("Explore logical ambiguity")).click()
        expect(page.get_by_role("heading",name="Logical ambiguity",exact=True)).to_be_visible()
        page.get_by_role("checkbox",name="Reveal exterior and paths").check()
        page.get_by_label("Fault realization").select_option("1")
        expect(page.locator("#amb-status")).to_contain_text("Leave clear")
        expect(page.locator("#amb-status")).to_contain_text("Logical winding")
        page.get_by_role("combobox",name="Geometry",exact=True).select_option("guard")
        expect(page.locator("#amb-status")).to_contain_text("Commit then match cost")
        page.get_by_role("combobox",name="Geometry",exact=True).select_option("planar")
        page.get_by_label("Allowed support").select_option("both")
        expect(page.locator("#amb-status")).to_contain_text("Fails")
        page.get_by_role("combobox",name="Geometry",exact=True).select_option("spacetime")
        page.get_by_role("slider",name="Arrived detector slice").press("Home")
        expect(page.locator("#amb-status")).to_contain_text("Latest arrived slice")
        page.get_by_label("Posterior example").select_option("planar_correlated_full")
        expect(page.locator("#amb-posterior-data .v05-prob")).to_have_count(2)
        expect(page.get_by_role("row",name=re.compile(r"Nonlinear field.*10,726.*4,382"))).to_be_visible()
        page.get_by_label("Policy threshold").select_option("1.0")
        expect(page.get_by_role("row",name=re.compile(r"Nonlinear field.*41,933.*5,672"))).to_be_visible()
        with page.expect_download() as event:
            page.get_by_role("link",name="Download the paired comparison").click()
        assert event.value.path().read_text(encoding="utf-8").startswith("cell,seed,method,kind,cutoff,")
        page.get_by_text("How to compute expected logical harm",exact=True).click()
        expect(page.locator("main math")).to_be_visible()
        assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth")
        page.get_by_role("link", name="Laboratory", exact=True).click()
        expect(page.get_by_role("heading", name="Decoder laboratory")).to_be_visible()
        assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth")
        assert not errors, errors
        print("Home, witnesses, atlases, detector graphs, causal trace, logical ambiguity, MathML, downloads, mobile, and console passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("url")
    parser.add_argument("--channel", default=None)
    args = parser.parse_args()
    check(args.url,args.channel)
