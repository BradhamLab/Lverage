// Connects the circos page to Streamlit (custom component protocol, API version 1).
// Streamlit sends the plot data on the first render; the page sends back the locked
// items whenever they change, and its own height so the frame fits.
(function () {
  "use strict";
  function send(type, data) {
    window.parent.postMessage(Object.assign({isStreamlitMessage: true, type: type}, data), "*");
  }
  window.lvEmit = function (value) {
    send("streamlit:setComponentValue", {value: value, dataType: "json"});
  };

  // The plot follows the viewer's theme, which arrives with each render.
  function themeOf(theme) {
    return theme && theme.base === "dark" ? "dark" : "light";
  }

  var booted = false;
  var pendingTheme = null;
  window.addEventListener("message", function (event) {
    var message = event.data;
    if (!message || message.type !== "streamlit:render") return;
    var theme = themeOf(message.theme);
    if (booted) {
      if (theme !== document.documentElement.dataset.theme) window.__circos.setTheme(theme);
      window.__circos.setLogoColours(message.args.logo_colours);
      return;
    }
    if (pendingTheme !== null) return;               // circos.js is already loading
    pendingTheme = theme;
    document.documentElement.dataset.theme = theme;
    window.LV_DATA = JSON.parse(message.args.data);
    var script = document.createElement("script");
    script.src = "circos.js";
    script.onload = function () {
      booted = true;
      // Inside the viewer the theme belongs to each browser (Streamlit's Settings
      // menu); the plot follows it, so its own light/dark button is hidden here.
      var themeButton = document.getElementById("theme");
      if (themeButton) themeButton.hidden = true;
      window.__circos.setLogoColours(message.args.logo_colours);
    };
    document.body.appendChild(script);
  });

  var lastHeight = 0;
  function sendHeight() {
    var height = Math.ceil(document.documentElement.scrollHeight);
    if (height !== lastHeight) { lastHeight = height; send("streamlit:setFrameHeight", {height: height}); }
  }
  new ResizeObserver(sendHeight).observe(document.body);
  send("streamlit:componentReady", {apiVersion: 1});
})();
