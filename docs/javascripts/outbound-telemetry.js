(function () {
  "use strict";

  if (window.__ogOutboundTelemetryBound) return;
  window.__ogOutboundTelemetryBound = true;

  var REF_PARAMS = ["via", "ref", "referralCode", "REFERRALCODE"];

  function classifyOutbound(url, anchor) {
    var host = (url.hostname || "").toLowerCase().replace(/^www\./, "");
    var path = (url.pathname || "").toLowerCase();

    if (host === "dantelabs.com" || host.endsWith(".dantelabs.com")) {
      return { partner: "dante-labs", kind: "affiliate" };
    }
    if (host === "click.linksynergy.com" && url.searchParams.get("mid") === "53717") {
      return { partner: "familytreedna", kind: "affiliate" };
    }
    if (host === "partner.pcloud.com" || host === "pcloud.com") {
      return { partner: "pcloud", kind: "affiliate" };
    }
    if (host === "hostinger.com" || host.endsWith(".hostinger.com")) {
      return { partner: "hostinger", kind: "affiliate" };
    }
    if (host === "railway.com" || host === "railway.app") {
      return { partner: "railway", kind: "affiliate" };
    }
    if (host === "geiserx.github.io" && path.indexOf("/referrals") === 0) {
      return { partner: "referrals-hub", kind: "hub" };
    }
    if (host === "github.com" && path.indexOf("/sponsors/") === 0) {
      return { partner: "github-sponsors", kind: "support" };
    }
    if (host === "buymeacoffee.com") {
      return { partner: "buy-me-a-coffee", kind: "support" };
    }

    if (anchor.hasAttribute("data-outbound-ref")) {
      return {
        partner: anchor.getAttribute("data-outbound-ref") || host,
        kind: "affiliate",
      };
    }

    for (var i = 0; i < REF_PARAMS.length; i++) {
      if (url.searchParams.has(REF_PARAMS[i])) {
        return { partner: host, kind: "affiliate" };
      }
    }

    return null;
  }

  function handleClick(event) {
    if (event.type === "auxclick" && event.button !== 1) return;
    if (event.type === "click" && event.button !== 0) return;
    if (!event.target || typeof event.target.closest !== "function") return;

    var anchor = event.target.closest("a[href]");
    if (!anchor) return;

    var url;
    try {
      url = new URL(anchor.href, window.location.href);
    } catch (_err) {
      return;
    }

    if (url.protocol !== "http:" && url.protocol !== "https:") return;

    var match = classifyOutbound(url, anchor);
    if (!match) return;

    try {
      if (window.umami && typeof window.umami.track === "function") {
        window.umami.track("outbound-ref", {
          partner: match.partner,
          kind: match.kind,
          host: (url.hostname || "").toLowerCase().replace(/^www\./, ""),
          page: window.location.pathname || "/",
        });
      }
    } catch (_err) {
      // Never block navigation on telemetry errors.
    }
  }

  document.addEventListener("click", handleClick, { passive: true });
  document.addEventListener("auxclick", handleClick, { passive: true });
})();
