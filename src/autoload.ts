//auto-initialization

import type { StateManager } from "./ui/state";
import type { UIConfig } from './ui/ui';
import { GLViewer, createViewer } from "./GLViewer";
import { SurfaceType } from "./ProteinSurface4";
import { get, getbin, makeFunction, specStringToObject } from "./utilities";
import { CC } from "./colors";
import { isBinaryFormat, isPSEFormat, structureFormat } from "./parsers/formats";

export var autoinit = false;
export var processing_autoinit = false;

/**
 * Contains a dictionary of embedded viewers created from HTML elements
 * with the viewer_3Dmoljs CSS class, indexed by element ID or by an automatically
 * assigned number when no ID is present. Viewers created by createViewer() are
 * not added to this dictionary. Destroying an embedded viewer removes its entry.
*/
export var viewers: any = {};

/**
 * Create embedded viewers for elements with the viewer_3Dmoljs CSS class,
 * using their data attributes. Runs automatically when document.readyState
 * reaches "complete". Call after adding embedded-viewer elements dynamically;
 * each call processes all matching elements, including previously processed ones.
 * Loading remote data is asynchronous; use an element's data-callback attribute
 * to access its viewer after loading and initial styling.
 * @param {GLViewer} [viewer] - Existing viewer used by the render-test harness.
 * Normally omit this argument to create a viewer for each element.
 * @param {function} [callback] - Harness callback, called with each initialized viewer.
 * @see {@tutorial embeddable}
 */
export function autoload(viewer?: any, callback?: (arg0: any) => void) {
    var i: string | number, dataname: string, type: string;
    const canceled = (glviewer: GLViewer) => {
        if (!glviewer?.isDestroyed?.() && glviewer?.ui?.learning?.getRole() !== 'student') return false;
        processing_autoinit = false;
        return true;
    };
    if (document.querySelector(".viewer_3Dmoljs") != null)
        autoinit = true;

    if (autoinit) {
        processing_autoinit = true;
        viewer = (viewer != undefined) ? viewer : null;
        var nviewers = 0;
        document.querySelectorAll<HTMLInputElement>(".viewer_3Dmoljs").forEach(viewerdiv => {
            var datauri = [];
            var datatypes = [];
            var uri = '';

            if (viewerdiv.style.position == 'static') {
                //slight hack - canvas needs this element to be positioned
                viewerdiv.style.position = 'relative';
            }

            var UI:any = null;

            type = null;
            if (viewerdiv.dataset.pdb) {
                datauri.push("https://files.rcsb.org/view/" + viewerdiv.dataset.pdb + ".pdb");
                datatypes.push("pdb");
            } else if (viewerdiv.dataset.cid) {
                //this doesn't actually work since pubchem does have CORS enabled
                datatypes.push("sdf");
                datauri.push("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/" + viewerdiv.dataset.cid +
                    "/SDF?record_type=3d");
            }
            else if (viewerdiv.dataset.href || viewerdiv.dataset.url) {
                if (viewerdiv.dataset.href)
                    uri = viewerdiv.dataset.href;
                else
                    uri = viewerdiv.dataset.url;
                datauri.push(uri);
                type = structureFormat(uri);
                datatypes.push(type);

                var molName = uri.substring(uri.lastIndexOf('/') + 1, uri.lastIndexOf('.'));
                if (molName == '/')
                    molName = uri.substring(uri.lastIndexOf('/') + 1);

                viewerdiv.dataset[datatypes[datatypes.length - 1]] = molName;
            }

            let divdata = viewerdiv.dataset;
            for (i in divdata) {
                if ((i.substring(0, 3) === "pdb" && (i !== "pdb"))) {
                    datauri.push("https://files.rcsb.org/view/" + divdata[i] + ".pdb");
                    datatypes.push('pdb');

                } else if (i.substring(0, 4) === "href" && (i !== "href")) {
                    uri = divdata[i];
                    datauri.push(uri);
                    datatypes.push(structureFormat(uri));
                } else if (i.substring(0, 3) === "cid" && (i !== "cid")) {
                    datauri.push("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/" + divdata[i] + "/SDF?record_type=3d");
                    datatypes.push('sdf');
                }
            }
            var options = {};
            if (viewerdiv.dataset.options)
                options = specStringToObject(viewerdiv.dataset.options);

            //note that data tags must be lowercase
            var bgcolor = CC.color(viewerdiv.dataset.backgroundcolor);
            var bgalpha: string | number = viewerdiv.dataset.backgroundalpha;
            bgalpha = (bgalpha == undefined) ? 1.0 : parseFloat(bgalpha);
            var hasExplicitStyle = !!viewerdiv.dataset.style;
            var style = { line: {} };
            if (hasExplicitStyle) style = specStringToObject(viewerdiv.dataset.style);
            var select = {};
            if (viewerdiv.dataset.select) select = specStringToObject(viewerdiv.dataset.select);
            var selectstylelist = [];
            var surfaces = [];
            var labels = [];
            var zoomto = {};
            var spin = null;
            var d = viewerdiv.dataset;

            //let users specify individual but matching select/style/surface tags, eg.
            //data-select1 data-style1
            var stylere = /style(.+)/;
            var surfre = /surface(.*)/;
            var reslabre = /labelres(.*)/;
            var keys = [];
            for (dataname in d) {
                if (Object.prototype.hasOwnProperty.call(d, dataname)) {
                    keys.push(dataname);
                }
            }
            keys.sort();
            for (i = 0; i < keys.length; i++) {
                dataname = keys[i];
                var m = stylere.exec(dataname);
                var selname: string, newsel: any, styleobj: any;
                if (m) {
                    selname = "select" + m[1];
                    newsel = specStringToObject(d[selname]);
                    styleobj = specStringToObject(d[dataname]);
                    selectstylelist.push([newsel, styleobj]);
                }
                m = surfre.exec(dataname);
                if (m) {
                    selname = "select" + m[1];
                    newsel = specStringToObject(d[selname]);
                    styleobj = specStringToObject(d[dataname]);
                    surfaces.push([newsel, styleobj]);
                }
                m = reslabre.exec(dataname);
                if (m) {
                    selname = "select" + m[1];
                    newsel = specStringToObject(d[selname]);
                    styleobj = specStringToObject(d[dataname]);
                    labels.push([newsel, styleobj]);
                }
                if (dataname == "zoomto") {
                    zoomto = specStringToObject(d[dataname]);
                }
                if (dataname == "spin") {
                    spin = specStringToObject(d[dataname]);
                }
            }

            //apply all the selections/styles parsed out above to the passed viewer
            var applyStyles = function (glviewer: GLViewer) {
                if (canceled(glviewer)) return;
                if (UI && hasExplicitStyle) {
                    // Record UI layers before applying them so the initial appearance
                    // can be restored when a layer is disabled or removed.
                    UI.createSelectionAndStyle(select, style);
                } else if (hasExplicitStyle) {
                    glviewer.setStyle(select, style);
                } else if (!datatypes.some(isPSEFormat) && !isPSEFormat(viewerdiv.dataset.type || viewerdiv.dataset.datatype || '')) {
                    // Preserve styles embedded in molecular files.
                    glviewer.addStyle(select, style);
                }

                for (i = 0; i < selectstylelist.length; i++) {
                    if (canceled(glviewer)) return;
                    let sel = selectstylelist[i][0] || {};
                    let sty = selectstylelist[i][1] || { "line": {} };
                    if (UI) {
                        UI.createSelectionAndStyle(sel, sty);
                    } else {
                        glviewer.setStyle(sel, sty);
                    }
                }
                for (i = 0; i < surfaces.length; i++) {
                    if (canceled(glviewer)) return;
                    let sel = surfaces[i][0] || {};
                    let sty = surfaces[i][1] || {};
                    if (UI) {
                        UI.addSurface(SurfaceType.VDW, sty, sel).catch(error => {
                            console.warn("Unable to create UI surface:", error);
                        });
                    }
                    else {
                        glviewer.addSurface(SurfaceType.VDW, sty, sel, sel);
                    }

                }
                for (i = 0; i < labels.length; i++) {
                    if (canceled(glviewer)) return;
                    let sel = labels[i][0] || {};
                    let sty = labels[i][1] || {};
                    glviewer.addResLabels(sel, sty);
                }

                if (canceled(glviewer)) return;
                glviewer.render();
                if (canceled(glviewer)) return;
                glviewer.zoomTo(zoomto);

                if (spin && !canceled(glviewer)) {
                    glviewer.spin(spin.axis, spin.speed);
                }
            };

            let glviewer = viewer;
            try {
                var config: any = specStringToObject(viewerdiv.dataset.config) || {};
                if (config.backgroundColor === undefined) config.backgroundColor = bgcolor;
                if (config.backgroundAlpha === undefined) config.backgroundAlpha = bgalpha;
                if (glviewer == null) {
                    glviewer = viewers[viewerdiv.id || nviewers++] = createViewer(viewerdiv, config);
                } else {
                    glviewer.setBackgroundColor(config.backgroundColor, config.backgroundAlpha);
                    glviewer.setConfig(config);
                    if (UI) 
                        UI.initiateUI();
                }

                const StateManagerClass = (window.$3Dmol as typeof window.$3Dmol & {
                    StateManager?: typeof StateManager
                })?.StateManager;
                const uiEnabled = !!viewerdiv.dataset.ui && viewerdiv.dataset.ui !== 'false';
                const learning = viewerdiv.dataset.learning;
                const learningEnabled = learning !== undefined && learning !== 'false';
                const uiOptions: UIConfig = {
                    edit: viewerdiv.dataset.uiEdit === undefined ? uiEnabled : viewerdiv.dataset.uiEdit !== 'false',
                    trajectory: viewerdiv.dataset.uiTrajectory === undefined ? uiEnabled : viewerdiv.dataset.uiTrajectory !== 'false'
                };
                if (learningEnabled) uiOptions.learning = {
                    mode: learning === 'hidden' ? 'hidden' : 'button',
                    ...(viewerdiv.dataset.learningServer ? { server: viewerdiv.dataset.learningServer } : {}),
                    ...(viewerdiv.dataset.learningSession ? { session: viewerdiv.dataset.learningSession } : {}),
                    ...(viewerdiv.dataset.learningHotkey ? { hotkey: viewerdiv.dataset.learningHotkey } : {})
                };
                const hasUIOptions = ['ui', 'uiEdit', 'uiTrajectory'].some(key => viewerdiv.dataset[key] !== undefined);
                if (StateManagerClass && (learningEnabled || uiOptions.edit || uiOptions.trajectory || (glviewer.ui && (hasUIOptions || learning !== undefined)))) {
                    if (glviewer.ui) {
                        UI = glviewer.ui;
                        UI.setControls(uiOptions);
                        if (learningEnabled && !UI.learning) UI.enableLearning(uiOptions.learning);
                        else if (learning === 'false') UI.enableLearning(false);
                    } else {
                        UI = new StateManagerClass(glviewer, uiOptions);
                    }
                }
            } catch (error) {
                console.log(error);
                //for autoload, provide a useful error message
                viewerdiv.textContent = error instanceof Error ? error.message : "Unable to initialize the viewer.";
            }

            if (datauri.length != 0) {
                //load multiple data elements in serial
                let i = 0;
                const load = (index: number) => {
                    const format = viewerdiv.dataset.type || viewerdiv.dataset.datatype || datatypes[index];
                    return isBinaryFormat(format) ? getbin(datauri[index]) : get(datauri[index]);
                };
                let process = ((viewerdiv, glviewer) => function (moldata: any) {
                    if (canceled(glviewer)) return;
                    //add moldata to viewer and load next model
                    uri = datauri[i]; //this is where the moldata came from
                    var type = viewerdiv.dataset.type || viewerdiv.dataset.datatype || datatypes[i];
                    glviewer.addModel(moldata, type, options);
                    if (canceled(glviewer)) return;
                    if (UI) {
                        var modelName = viewerdiv.dataset[datatypes[i]];
                        UI.setModelTitle(modelName);
                    }
                    if (canceled(glviewer)) return;
                    i +=1;
                    if (i < datauri.length) {
                        load(i).then(process);
                    }
                    else {
                        // or finalize if this is the last model
                        applyStyles(glviewer);
                        if (canceled(glviewer)) return;
                        if (viewerdiv.dataset.callback) {
                            //evaluate javascript in the string, if it resolves to a function,
                            //call it with the viewer
                            let runres = makeFunction(viewerdiv.dataset.callback);
                            runres(glviewer);                            
                        }
                        processing_autoinit = false;
                        if (callback && !canceled(glviewer)) callback(glviewer);
                    }
                })(viewerdiv,glviewer);

                load(0).then(process);
            }
            else {

                if (canceled(glviewer)) return;
                if (viewerdiv.dataset.element) {
                    var moldataid = "#" + viewerdiv.dataset.element;
                    var molelem = document.querySelector(moldataid);
                    var moldata = molelem ? molelem.textContent : "";
                    type = viewerdiv.dataset.type || viewerdiv.dataset.datatype;
                    glviewer.addModel(moldata, type, options);
                }

                applyStyles(glviewer);
                if (canceled(glviewer)) return;
                if (viewerdiv.dataset.callback) {
                    //evaluate javascript in the string, if it resolves to a function,
                    //call it with the viewer
                    let runres = makeFunction(viewerdiv.dataset.callback);
                    runres(glviewer);                    
                }
                processing_autoinit = false;
                if (callback && !canceled(glviewer))
                    callback(glviewer);
            }
        });
    }
};



document.onreadystatechange = () => {
    if (document.readyState === "complete") {
        autoload();
    }
};
