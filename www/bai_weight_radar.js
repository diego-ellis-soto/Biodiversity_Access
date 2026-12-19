// Draggable four-spoke radar for weighting the BAI dimensions.
//
// Each spoke is one dimension. Dragging its dot outward gives the dimension
// more weight, inward less. The weights are the dot positions rescaled to sum
// to 100%, so only their relative lengths matter. The labels update while
// dragging; the weights are sent to Shiny (as input[<container id>], a named
// list of fractions) when the dot is released, so the scores are recomputed
// once per adjustment rather than on every mouse move.
//
// Markup expected (built by bai_weight_radar_input() in app.R):
//   <div class="bai-weight-radar" id="..." data-dimensions='[{key,label,color}, ...]'>
//     <svg></svg> <a class="bai-weight-reset">...</a>
//   </div>
(function () {
  var SVG_NS = "http://www.w3.org/2000/svg";
  var WIDTH = 340, HEIGHT = 250;
  var CENTRE_X = WIDTH / 2, CENTRE_Y = HEIGHT / 2;
  var RADIUS = 78;          // spoke length
  var START_POSITION = 0.5; // every dot starts halfway out: equal weights
  var MIN_POSITION = 0.0;

  function svgElement(name, attributes) {
    var element = document.createElementNS(SVG_NS, name);
    for (var key in attributes) element.setAttribute(key, attributes[key]);
    return element;
  }

  function initialise(container) {
    if (container.dataset.ready) return;
    container.dataset.ready = "true";

    var dimensions = JSON.parse(container.dataset.dimensions);
    var svg = container.querySelector("svg");
    svg.setAttribute("viewBox", "0 0 " + WIDTH + " " + HEIGHT);

    // Spokes point up, right, down, left (clockwise from the top)
    dimensions.forEach(function (dimension, index) {
      var angle = -Math.PI / 2 + index * (2 * Math.PI / dimensions.length);
      dimension.unitX = Math.cos(angle);
      dimension.unitY = Math.sin(angle);
      dimension.position = START_POSITION;
    });

    function pointOn(dimension, position) {
      return {
        x: CENTRE_X + dimension.unitX * RADIUS * position,
        y: CENTRE_Y + dimension.unitY * RADIUS * position
      };
    }

    // Background rings at 25, 50, 75 and 100% of the spoke
    [0.25, 0.5, 0.75, 1].forEach(function (ring) {
      var corners = dimensions.map(function (dimension) {
        var point = pointOn(dimension, ring);
        return point.x + "," + point.y;
      });
      svg.appendChild(svgElement("polygon", {
        points: corners.join(" "), fill: "none",
        stroke: ring === 0.5 ? "#b9c4bd" : "#e1e6e2",
        "stroke-dasharray": ring === 0.5 ? "4 3" : "none"
      }));
    });

    // Spokes
    dimensions.forEach(function (dimension) {
      var end = pointOn(dimension, 1);
      svg.appendChild(svgElement("line", {
        x1: CENTRE_X, y1: CENTRE_Y, x2: end.x, y2: end.y, stroke: "#cfd6d1"
      }));
    });

    // The weight polygon joining the four dots
    var shape = svgElement("polygon", {
      fill: "rgba(47,133,90,0.16)", stroke: "#2f855a", "stroke-width": 2, "stroke-linejoin": "round"
    });
    svg.appendChild(shape);

    // Labels (dimension name and its weight) beyond the end of each spoke
    dimensions.forEach(function (dimension) {
      var anchorPoint = pointOn(dimension, 1);
      var anchor = Math.abs(dimension.unitX) < 0.01 ? "middle" : (dimension.unitX > 0 ? "start" : "end");
      var labelX = anchorPoint.x + dimension.unitX * 12;
      var labelY = anchorPoint.y + dimension.unitY * 14 + (dimension.unitY < -0.5 ? -14 : (dimension.unitY > 0.5 ? 8 : -4));
      var label = svgElement("text", {
        x: labelX, y: labelY, "text-anchor": anchor,
        "font-size": 11.5, "font-weight": 700, fill: dimension.color
      });
      // Side labels have little room: break them over two lines
      var sideLabel = Math.abs(dimension.unitX) > 0.5;
      var lines = sideLabel ? dimension.label.split(" ") : [dimension.label];
      if (lines.length > 2) lines = [lines[0], lines.slice(1).join(" ")];
      if (lines.length === 2) labelY -= 13;
      label.setAttribute("y", labelY);
      lines.forEach(function (line, lineIndex) {
        var span = svgElement("tspan", { x: labelX, dy: lineIndex === 0 ? 0 : 13 });
        span.textContent = line;
        label.appendChild(span);
      });
      dimension.weightText = svgElement("text", {
        x: labelX, y: labelY + 15 + 13 * (lines.length - 1), "text-anchor": anchor,
        "font-size": 14, "font-weight": 700, fill: "#26352d"
      });
      svg.appendChild(label);
      svg.appendChild(dimension.weightText);
    });

    // Weights: the dot positions rescaled to sum to 1 (equal if all are at 0)
    function weights() {
      var total = dimensions.reduce(function (sum, dimension) { return sum + dimension.position; }, 0);
      var result = {};
      dimensions.forEach(function (dimension) {
        result[dimension.key] = total > 0 ? dimension.position / total : 1 / dimensions.length;
      });
      return result;
    }

    function redraw() {
      var current = weights();
      shape.setAttribute("points", dimensions.map(function (dimension) {
        var point = pointOn(dimension, dimension.position);
        return point.x + "," + point.y;
      }).join(" "));
      dimensions.forEach(function (dimension) {
        var point = pointOn(dimension, dimension.position);
        dimension.dot.setAttribute("cx", point.x);
        dimension.dot.setAttribute("cy", point.y);
        dimension.weightText.textContent = Math.round(100 * current[dimension.key]) + "%";
        dimension.dot.setAttribute("aria-valuenow", Math.round(100 * current[dimension.key]));
      });
    }

    function sendToShiny() {
      if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue(container.id, weights());
    }

    // Draggable dots, one per spoke. Arrow keys work too.
    dimensions.forEach(function (dimension) {
      var dot = svgElement("circle", {
        r: 9, fill: dimension.color, stroke: "#ffffff", "stroke-width": 2.5,
        tabindex: 0, role: "slider", "aria-label": dimension.label + " weight (%)",
        "aria-valuemin": 0, "aria-valuemax": 100
      });
      dot.style.cursor = "grab";
      dot.style.touchAction = "none";
      dimension.dot = dot;
      svg.appendChild(dot);

      // Position along the spoke of a pointer event, clamped to the spoke
      function positionOf(event) {
        var box = svg.getBoundingClientRect();
        var x = (event.clientX - box.left) * (WIDTH / box.width) - CENTRE_X;
        var y = (event.clientY - box.top) * (HEIGHT / box.height) - CENTRE_Y;
        var along = (x * dimension.unitX + y * dimension.unitY) / RADIUS;
        return Math.max(MIN_POSITION, Math.min(1, along));
      }

      dot.addEventListener("pointerdown", function (event) {
        dot.setPointerCapture(event.pointerId);
        dot.style.cursor = "grabbing";
        event.preventDefault();
      });
      dot.addEventListener("pointermove", function (event) {
        if (!dot.hasPointerCapture(event.pointerId)) return;
        dimension.position = positionOf(event);
        redraw();
      });
      dot.addEventListener("pointerup", function (event) {
        if (!dot.hasPointerCapture(event.pointerId)) return;
        dot.releasePointerCapture(event.pointerId);
        dot.style.cursor = "grab";
        sendToShiny();
      });
      dot.addEventListener("keydown", function (event) {
        var step = { ArrowUp: 0.05, ArrowRight: 0.05, ArrowDown: -0.05, ArrowLeft: -0.05 }[event.key];
        if (step === undefined) return;
        dimension.position = Math.max(MIN_POSITION, Math.min(1, dimension.position + step));
        redraw();
        sendToShiny();
        event.preventDefault();
      });
    });

    container.querySelector(".bai-weight-reset").addEventListener("click", function (event) {
      event.preventDefault();
      dimensions.forEach(function (dimension) { dimension.position = START_POSITION; });
      redraw();
      sendToShiny();
    });

    redraw();
  }

  function initialiseAll() {
    document.querySelectorAll(".bai-weight-radar").forEach(initialise);
  }
  document.addEventListener("DOMContentLoaded", initialiseAll);
  // Equal weights are also the server-side default, so nothing needs sending
  // until the user moves a dot.
  if (document.readyState !== "loading") initialiseAll();
})();
