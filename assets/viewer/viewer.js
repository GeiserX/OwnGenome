// The page of scripts/owngenome-view.sh: reads config.json from the local server
// (og view serve) and opens igv.js on it at the locus in the URL
// after '#', else the one the config names. The report's links set that
// part, so a click on a finding opens the reads at it.
//
// The state goes on <html data-pgp-status>: "loading", "ready",
// "track failed: <status>" or "error: <why>"; a request the
// Content-Security-Policy blocked is added to data-pgp-blocked, the config's
// notes (why a VCF is not shown) to data-pgp-notes, the note on a reads
// index still being built to data-pgp-pending, and what the page says
// about a track the server refused to data-pgp-track-errors. rust/crates/og-live/tests/port_viewer.rs reads them from a
// headless browser.
"use strict";

(function () {
  const root = document.documentElement;
  const blocked = [];

  document.addEventListener("securitypolicyviolation", function (e) {
    blocked.push(e.violatedDirective + " " + (e.blockedURI || ""));
    root.dataset.pgpBlocked = blocked.join(" | ");
  });

  // The error box (role="alert") says what failed, what to check, and offers Try again, which
  // loads the page again.
  function fail(why) {
    root.dataset.pgpStatus = "error: " + why;
    const box = document.getElementById("error");
    const what = document.createElement("p");
    what.textContent = "The viewer could not start: " + why;
    const next = document.createElement("p");
    next.textContent = "Check that owngenome-view.sh, or the live site, is still running, then try again.";
    const retry = document.createElement("button");
    retry.type = "button";
    retry.textContent = "Try again";
    retry.addEventListener("click", function () {
      window.location.reload();
    });
    box.replaceChildren(what, next, retry);
    box.hidden = false;
  }

  // A track whose data request fails: 413 when a view needs more of a VCF
  // in one read than the server sends (zoom in); any other failure (409 or
  // 503 when the VCF changed or cannot be read, 404 when a file is gone)
  // says to reload. igv.js does not try again by itself, so the page says
  // what to do, beside the notes, and no longer reports "ready".
  const trackErrors = [];
  function trackFailed(status) {
    const msg = status === 413
      ? "Zoom in to view variants: this view needs more than 16 MiB of the VCF in one read."
      : "A track's file changed or cannot be read now: reload the page to see it.";
    root.dataset.pgpStatus = "track failed: " + status;
    if (trackErrors.indexOf(msg) >= 0) {
      return;
    }
    trackErrors.push(msg);
    root.dataset.pgpTrackErrors = trackErrors.join(" | ");
    const box = document.getElementById("notes");
    const p = document.createElement("p");
    p.textContent = msg;
    box.append(p);
    box.hidden = false;
  }
  // igv.js reads every file through XMLHttpRequest.
  const open = XMLHttpRequest.prototype.open;
  XMLHttpRequest.prototype.open = function (method, url) {
    if (/(^|\/)data\//.test(String(url))) {
      this.addEventListener("loadend", function () {
        if (this.status >= 400) {
          trackFailed(this.status);
        }
      });
    }
    return open.apply(this, arguments);
  };

  // The config's notes, each shown once, above the others, and listed on
  // data-pgp-notes. A later config (once the reads index is built) can add some.
  const shownNotes = [];
  function showNotes(list) {
    const fresh = (Array.isArray(list) ? list : []).filter(function (n) {
      return shownNotes.indexOf(n) < 0;
    });
    if (!fresh.length) {
      return;
    }
    const box = document.getElementById("notes");
    box.prepend(...fresh.map(function (n) {
      const p = document.createElement("p");
      p.textContent = n;
      return p;
    }));
    box.hidden = false;
    shownNotes.push(...fresh);
    root.dataset.pgpNotes = shownNotes.join(" | ");
  }

  function locusFromHash() {
    try {
      return decodeURIComponent(window.location.hash.slice(1)).trim();
    } catch (e) {
      return "";
    }
  }

  async function start() {
    if (typeof igv === "undefined") {
      fail("igv.min.js did not load");
      return;
    }
    const resp = await fetch("config.json", { cache: "no-store" });
    if (!resp.ok) {
      fail("config.json answered " + resp.status);
      return;
    }
    const cfg = await resp.json();
    cfg.tracks.forEach(function (track) {
      if (track.type === "alignment") {
        track.visibilityWindow = 50000;
      }
    });
    // A VCF the server cannot show (no index can be built and it is too large to load whole)
    // is left out of the tracks; the config says why, and the page shows it.
    showNotes(cfg.notes);
    document.getElementById("sample").textContent = cfg.sample;
    document.title = cfg.sample + " - Genome viewer";
    const browser = await igv.createBrowser(document.getElementById("igv"), {
      reference: cfg.reference,
      locus: locusFromHash() || cfg.locus,
      tracks: cfg.tracks,
      showCenterGuide: true,
      // igv.js otherwise fetches its genome list from igv.org at start.
      loadDefaultGenomes: false,
    });
    function followLocus() {
      const locus = locusFromHash();
      if (locus) {
        browser.search(locus);
      }
    }
    // igv.js keeps bases per pixel on resize. While igv still shows the locus the URL asks
    // for, a resize applies that locus again. Once the reader pans, zooms or types a locus in
    // igv, igv keeps the reader's place, until the URL asks for a new locus. The events
    // come out of igv's shadow root, because pointer, wheel and key events are composed.
    let follow = true;
    ["pointerdown", "wheel", "keydown"].forEach(function (type) {
      document.getElementById("igv").addEventListener(type, function () {
        follow = false;
      }, { capture: true, passive: true });
    });
    window.addEventListener("hashchange", function () {
      follow = true;
      followLocus();
    });
    let resizeTimer;
    window.addEventListener("resize", function () {
      window.clearTimeout(resizeTimer);
      resizeTimer = window.setTimeout(function () {
        if (follow) {
          followLocus();
        }
      }, 100);
    });
    root.dataset.pgpTracks = String(cfg.tracks.length);
    if (!trackErrors.length) {
      root.dataset.pgpStatus = "ready";
    }
    if (typeof cfg.pending === "string") {
      awaitReads(browser, cfg.pending, cfg.tracks.length);
    }
  }

  // While the server builds the reads index, the config leaves the reads out
  // and says how far the build is (cfg.pending). The page shows that note, asks
  // for the config again every 5 seconds, and adds the reads track when the
  // config has it. Every other track works meanwhile.
  function awaitReads(browser, note, shown) {
    const box = document.getElementById("notes");
    const p = document.createElement("p");
    box.prepend(p);
    box.hidden = false;
    function say(text) {
      p.textContent = text;
      root.dataset.pgpPending = text;
    }
    say(note);
    let transientErrors = 0;
    function stopWith(msg) {
      say(msg);
      delete root.dataset.pgpPending;
      root.dataset.pgpStatus = "error";
    }
    function again() {
      window.setTimeout(async function () {
        let cfg;
        try {
          const resp = await fetch("config.json", { cache: "no-store" });
          if (!resp.ok) {
            if (resp.status === 401 || resp.status === 403) {
              stopWith("Session expired. Reload the page to sign in again.");
              return;
            }
            if (
              resp.status >= 400 &&
              resp.status < 500 &&
              resp.status !== 408 &&
              resp.status !== 429
            ) {
              const why = (await resp.text()).trim();
              stopWith(
                why ||
                  "The viewer could not reload its configuration (" +
                    resp.status +
                    "). Reload the page."
              );
              return;
            }
            if (++transientErrors >= 5) {
              stopWith(
                "Could not reach the viewer (" +
                  resp.status +
                  "). Reload the page to try again."
              );
              return;
            }
            again();
            return;
          }
          cfg = await resp.json();
          transientErrors = 0;
        } catch (e) {
          if (++transientErrors >= 5) {
            stopWith(
              "Lost connection to the viewer. Reload the page to try again."
            );
            return;
          }
          again();
          return;
        }
        const reads = cfg.tracks.find(function (t) {
          return t.type === "alignment";
        });
        if (reads) {
          reads.visibilityWindow = 50000;
          p.remove();
          delete root.dataset.pgpPending;
          // Notes that come with the reads, such as a stale index beside them.
          showNotes(cfg.notes);
          box.hidden = !box.childElementCount;
          try {
            await browser.loadTrack(reads);
            root.dataset.pgpTracks = String(shown + 1);
          } catch (e) {
            trackFailed(0);
          }
        } else if (typeof cfg.pending === "string") {
          say(cfg.pending);
          again();
        } else {
          // No reads: the config says why.
          p.remove();
          delete root.dataset.pgpPending;
          showNotes(cfg.notes);
          box.hidden = !box.childElementCount;
        }
      }, 5000);
    }
    again();
  }

  start().catch(function (e) {
    fail(String((e && e.message) || e));
  });
})();
