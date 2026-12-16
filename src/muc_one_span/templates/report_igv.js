let igvBrowser = null;

function initialRowIndex() {
    if (!tableJson || !tableJson.rows) return 0;
    const found = tableJson.rows.findIndex(function (rowData) {
        return preferredRowNames.indexOf(String(rowData[rowData.length - 1])) !== -1;
    });
    return found === -1 ? 0 : found;
}

function describeRow(headers, rowData) {
    const parts = [];
    for (let i = 1; i < headers.length; i++) {
        parts.push(headers[i] + " " + rowData[i]);
    }
    return parts.join(", ");
}

function selectRow(row, button) {
    document.querySelectorAll("#variant_table tbody tr").forEach(function (candidate) {
        const selected = candidate === row;
        candidate.setAttribute("aria-selected", String(selected));
        const candidateBtn = candidate.querySelector("button");
        if (candidateBtn) candidateBtn.textContent = selected ? "Showing" : "Show";
    });
    button.focus();
}

function showSession(row, button) {
    const session = sessionDictionary[row.dataset.id];
    if (!igvBrowser || !session) return;
    igvBrowser.loadSession({url: session}).then(function () {
        selectRow(row, button);
    });
}

function initTable() {
    const host = document.getElementById("tableSelectorDiv");
    if (!host || !tableJson || !tableJson.headers || !tableJson.rows) return;
    const table = document.createElement("table");
    table.id = "variant_table";
    const head = table.createTHead();
    const headerRow = head.insertRow();
    const viewHeader = document.createElement("th");
    viewHeader.scope = "col";
    viewHeader.textContent = "View";
    headerRow.appendChild(viewHeader);

    tableJson.headers.slice(1).forEach(function (header) {
        const cell = document.createElement("th");
        cell.scope = "col";
        cell.textContent = header;
        headerRow.appendChild(cell);
    });

    const body = table.createTBody();
    const initial = initialRowIndex();
    tableJson.rows.forEach(function (rowData, rowIndex) {
        const row = body.insertRow();
        row.dataset.id = rowData[0];
        row.setAttribute("aria-selected", String(rowIndex === initial));
        const action = row.insertCell();
        const button = document.createElement("button");
        button.type = "button";
        button.textContent = rowIndex === initial ? "Showing" : "Show";
        button.setAttribute("aria-label", button.textContent + " " + describeRow(tableJson.headers, rowData));
        button.addEventListener("click", function () {
            showSession(row, button);
        });
        action.appendChild(button);

        rowData.slice(1).forEach(function (value) {
            const cell = row.insertCell();
            cell.textContent = value;
        });
    });
    host.appendChild(table);
}

function setIgvState(message) {
    const state = document.getElementById("igvState");
    if (state) state.textContent = message;
}

async function loadIgv() {
    if (typeof IGV_GZ_B64 === "undefined" || typeof DecompressionStream === "undefined") {
        return null;
    }
    const bytes = Uint8Array.from(atob(IGV_GZ_B64), function (c) { return c.charCodeAt(0); });
    const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
    const source = await new Response(stream).text();
    (0, eval)(source);
    return window.igv;
}

document.addEventListener("DOMContentLoaded", function () {
    initTable();
    if (typeof sessionDictionary !== "undefined" && Object.keys(sessionDictionary).length > 0) {
        loadIgv().then(function (igv) {
            if (!igv) {
                setIgvState("The alignment browser library is unavailable. The variant table remains complete.");
                return;
            }
            const igvDiv = document.getElementById("igvDiv");
            if (!igvDiv) return;
            const firstKey = tableJson && tableJson.rows && tableJson.rows.length
                ? String(tableJson.rows[initialRowIndex()][0])
                : Object.keys(sessionDictionary)[0];
            const options = {
                sessionURL: sessionDictionary[firstKey],
                showChromosomeWidget: false,
                showCenterGuide: true,
                search: false,
                loadDefaultGenomes: false,
            };
            igv.createBrowser(igvDiv, options).then(function (browser) {
                igvBrowser = browser;
                const state = document.getElementById("igvState");
                if (state) state.remove();
            }).catch(function (error) {
                setIgvState("The alignment browser could not be started: " + String(error));
            });
        }).catch(function (error) {
            setIgvState("The alignment browser could not be loaded: " + String(error));
        });
    }
});
