(function () {
  "use strict";

  var FILTER_GROUPS = [
    {
      key: "region",
      label: "Region",
      options: [
        { value: "all", label: "All" },
        { value: "eu", label: "Sells in the EU" },
        { value: "worldwide", label: "Worldwide" },
      ],
    },
    {
      key: "platform",
      label: "Platform",
      options: [
        { value: "all", label: "All" },
        { value: "illumina", label: "Illumina" },
        { value: "mgi", label: "MGI-DNBSEQ" },
        { value: "pacbio", label: "PacBio" },
      ],
    },
    {
      key: "rawData",
      label: "Raw data",
      options: [
        { value: "all", label: "All" },
        { value: "fastq-bam", label: "FASTQ+BAM" },
        { value: "cram", label: "CRAM" },
        { value: "vcf", label: "VCF" },
      ],
    },
  ];

  var SORT_OPTIONS = [
    { value: "default", label: "Default" },
    { value: "price", label: "Price" },
    { value: "turnaround", label: "Turnaround" },
  ];

  // Prices are never converted: a row is compared only with rows in its own
  // currency. A row without a price sorts last.
  function parsePrice(text) {
    var match = (text || "").replace(/,/g, "").match(/([€$£])\s*(\d+(?:\.\d+)?)/);
    if (!match) return { currency: 3, amount: 0 };
    return { currency: "€$£".indexOf(match[1]), amount: parseFloat(match[2]) };
  }

  // The first duration of the cell in days, longest first: "6-8 weeks" is 56,
  // "5-7 months" is 213. A cell without a duration sorts last.
  function parseTurnaround(text) {
    var match = (text || "").match(/(\d+)(?:\s*[-–]\s*(\d+))?\s*(working days?|days?|weeks?|wk|months?)/i);
    if (!match) return { max: Number.MAX_VALUE, min: Number.MAX_VALUE };
    var unit = match[3].toLowerCase();
    var days = unit.indexOf("working") === 0 ? 1.4 : unit.charAt(0) === "d" ? 1 : unit.charAt(0) === "w" ? 7 : 30.4;
    return { max: (match[2] || match[1]) * days, min: match[1] * days };
  }

  function matchesRegion(value, filter) {
    if (filter === "all") return true;
    // A lab that ships worldwide also ships to the EU.
    if (filter === "eu") return /\b(eu|europe|worldwide)\b/.test(value);
    return value.indexOf(filter) !== -1;
  }

  function matchesPlatform(value, filter) {
    if (filter === "all") return true;
    if (filter === "illumina") return value.indexOf("illumina") !== -1;
    if (filter === "mgi") return value.indexOf("mgi") !== -1 || value.indexOf("dnbseq") !== -1;
    if (filter === "pacbio") return value.indexOf("pacbio") !== -1;
    return true;
  }

  function matchesRawData(value, filter) {
    if (filter === "all") return true;
    if (filter === "fastq-bam") {
      return value.indexOf("fastq") !== -1 && value.indexOf("bam") !== -1;
    }
    if (filter === "cram") return value.indexOf("cram") !== -1;
    if (filter === "vcf") return value.indexOf("vcf") !== -1;
    return true;
  }

  function enhanceMatrix(container) {
    if (!container || container.dataset.wgsMatrixInit === "1") return;
    var table = container.querySelector("table");
    if (!table || !table.tBodies || !table.tBodies[0]) return;

    var headers = Array.prototype.slice.call(table.querySelectorAll("thead th")).map(function (th) {
      return (th.textContent || "").trim().toLowerCase();
    });

    function colIndex(needles) {
      for (var i = 0; i < headers.length; i++) {
        for (var j = 0; j < needles.length; j++) {
          if (headers[i].indexOf(needles[j]) !== -1) return i;
        }
      }
      return -1;
    }

    var idxRegion = colIndex(["region"]);
    var idxPlatform = colIndex(["platform"]);
    var idxRaw = colIndex(["raw data", "format"]);
    var idxPrice = colIndex(["price"]);
    var idxTurnaround = colIndex(["turnaround"]);

    var tbody = table.tBodies[0];
    var rows = Array.prototype.slice.call(tbody.rows).map(function (tr, i) {
      var cellText = function (idx) {
        if (idx < 0 || !tr.cells[idx]) return "";
        return (tr.cells[idx].textContent || "").trim();
      };
      return {
        el: tr,
        origIndex: i,
        region: cellText(idxRegion).toLowerCase(),
        platform: cellText(idxPlatform).toLowerCase(),
        rawData: cellText(idxRaw).toLowerCase(),
        price: parsePrice(cellText(idxPrice)),
        turnaround: parseTurnaround(cellText(idxTurnaround)),
      };
    });

    if (rows.length === 0) return;

    var state = {
      region: "all",
      platform: "all",
      rawData: "all",
      sort: "default",
    };

    var controls = document.createElement("div");
    controls.className = "wgs-matrix__controls";
    controls.setAttribute("role", "region");
    controls.setAttribute("aria-label", "Filter and sort the lab table");

    var buttonsByGroup = {};

    function makeGroup(labelText, groupKey, options) {
      var group = document.createElement("div");
      group.className = "wgs-matrix__group";
      group.setAttribute("role", "group");
      group.setAttribute("aria-label", labelText);

      var label = document.createElement("span");
      label.className = "wgs-matrix__label";
      label.textContent = labelText;
      group.appendChild(label);

      var pills = document.createElement("div");
      pills.className = "wgs-matrix__pills";
      buttonsByGroup[groupKey] = [];

      options.forEach(function (opt) {
        var btn = document.createElement("button");
        btn.type = "button";
        btn.className = "wgs-matrix__pill";
        btn.textContent = opt.label;
        btn.dataset.value = opt.value;
        btn.setAttribute("aria-pressed", state[groupKey] === opt.value ? "true" : "false");
        btn.addEventListener("click", function () {
          state[groupKey] = opt.value;
          apply();
        });
        pills.appendChild(btn);
        buttonsByGroup[groupKey].push(btn);
      });

      group.appendChild(pills);
      return group;
    }

    FILTER_GROUPS.forEach(function (fg) {
      controls.appendChild(makeGroup(fg.label, fg.key, fg.options));
    });
    controls.appendChild(makeGroup("Sort by", "sort", SORT_OPTIONS));

    var meta = document.createElement("div");
    meta.className = "wgs-matrix__meta";

    var countEl = document.createElement("span");
    countEl.className = "wgs-matrix__count";
    countEl.setAttribute("aria-live", "polite");

    var resetBtn = document.createElement("button");
    resetBtn.type = "button";
    resetBtn.className = "wgs-matrix__reset";
    resetBtn.textContent = "Reset filters";
    resetBtn.hidden = true;
    resetBtn.addEventListener("click", function () {
      state.region = "all";
      state.platform = "all";
      state.rawData = "all";
      state.sort = "default";
      apply();
      // The button hides itself, so keep the keyboard focus in the controls.
      buttonsByGroup.region[0].focus();
    });

    meta.appendChild(countEl);
    meta.appendChild(resetBtn);
    controls.appendChild(meta);

    var emptyEl = document.createElement("p");
    emptyEl.className = "wgs-matrix__empty";
    emptyEl.textContent = "No row matches these filters. Reset the filters to see every row.";
    emptyEl.hidden = true;

    function apply() {
      Object.keys(buttonsByGroup).forEach(function (groupKey) {
        buttonsByGroup[groupKey].forEach(function (btn) {
          var active = btn.dataset.value === state[groupKey];
          btn.setAttribute("aria-pressed", active ? "true" : "false");
          btn.classList.toggle("is-active", active);
        });
      });

      var ordered = rows.slice().sort(function (a, b) {
        if (state.sort === "price") {
          return (
            a.price.currency - b.price.currency ||
            a.price.amount - b.price.amount ||
            a.origIndex - b.origIndex
          );
        }
        if (state.sort === "turnaround") {
          return (
            a.turnaround.max - b.turnaround.max ||
            a.turnaround.min - b.turnaround.min ||
            a.origIndex - b.origIndex
          );
        }
        return a.origIndex - b.origIndex;
      });

      var visible = 0;
      ordered.forEach(function (row) {
        var match =
          matchesRegion(row.region, state.region) &&
          matchesPlatform(row.platform, state.platform) &&
          matchesRawData(row.rawData, state.rawData);
        row.el.hidden = !match;
        if (match) visible++;
        tbody.appendChild(row.el);
      });

      countEl.textContent = "Showing " + visible + " of " + rows.length + " rows" +
        (state.sort === "price" ? ", by price within each currency (€, then $), not converted" : "") +
        (state.sort === "turnaround" ? ", by the longest time each lab states" : "");
      var isFiltered =
        state.region !== "all" ||
        state.platform !== "all" ||
        state.rawData !== "all" ||
        state.sort !== "default";
      resetBtn.hidden = !isFiltered;
      emptyEl.hidden = visible > 0;
    }

    var insertTarget = table.closest(".md-typeset__scrollwrap") || table;
    insertTarget.parentNode.insertBefore(controls, insertTarget);
    insertTarget.parentNode.insertBefore(emptyEl, insertTarget.nextSibling);

    container.dataset.wgsMatrixInit = "1";
    apply();
  }

  function initAll() {
    var nodes = document.querySelectorAll("[data-wgs-matrix]");
    for (var i = 0; i < nodes.length; i++) {
      enhanceMatrix(nodes[i]);
    }
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initAll);
  } else {
    initAll();
  }

  if (window.document$ && typeof window.document$.subscribe === "function") {
    window.document$.subscribe(initAll);
  }
})();
