(function () {
  "use strict";
  window.antics = window.antics || { event: function () {} };
  document.addEventListener("click", function (e) {
    var a = e.target && e.target.closest ? e.target.closest("a") : null;
    if (a && a.hostname && a.hostname !== location.hostname) {
      window.antics.event("Outbound Link", { url: a.href });
    }
  });

  if (typeof navigator !== "undefined" && navigator.modelContext && typeof navigator.modelContext.registerTool === "function") {
    var reg = function (tool) {
      try {
        navigator.modelContext.registerTool(tool);
      } catch (_) {}
    };
    reg({
      name: "get_dseams_docs_overview",
      description: "Return d-SEAMS engine manual overview, API sections, and documentation index URLs.",
      inputSchema: { type: "object", properties: {}, additionalProperties: false },
      annotations: { readOnlyHint: true },
      execute: async function () {
        return {
          name: "d-SEAMS Manual",
          url: "https://docs.dseams.info/",
          index: "https://docs.dseams.info/llms.txt",
          fullIndex: "https://docs.dseams.info/llms-full.txt",
          landing: "https://dseams.info/",
          wiki: "https://wiki.dseams.info/",
          repository: "https://github.com/d-SEAMS/seams-core"
        };
      }
    });
    reg({
      name: "get_dseams_docs_index",
      description: "Fetch the d-SEAMS manual Markdown documentation index.",
      inputSchema: { type: "object", properties: {}, additionalProperties: false },
      annotations: { readOnlyHint: true },
      execute: async function () {
        var r = await fetch("/llms.txt");
        return await r.text();
      }
    });
  }
})();
