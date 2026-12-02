/* Static dashboard. All cell coordinates and expression values come from dashboard.json. */
'use strict';
const $ = id => document.getElementById(id);
const number = value => Number(value).toLocaleString('en-US');
const fixed = (value, digits = 2) => Number(value).toFixed(digits);
const EVIDENCE = {
  'Cytotoxic CD8-like T cells': ['CD3D','CD8A','CD8B','CCL5','GZMK'],
  'B cells': ['CD79A','MS4A1','CD79B'],
  'CD4-like T cells': ['CD3D','CD3E','IL7R','CCR7'],
  'Classical monocytes': ['CD14','S100A8','S100A9','FCN1'],
  'NK cells': ['GNLY','GZMB','PRF1','NKG7'],
  'FCGR3A+ monocytes': ['FCGR3A','MS4A7','CDKN1C'],
  'Dendritic cells (cDC2-like)': ['FCER1A','CD1C','CLEC10A'],
  'Platelets': ['ITGA2B','GP9','PPBP','PF4','GNG11']
};
const CLUSTER_COLORS = ['#4C78A8','#F58518','#54A24B','#E45756','#9467BD','#B279A2','#E377C2','#7F7F7F','#BCBD22'];
const QC_LABELS = {total_counts:'Total UMI counts',n_genes:'Detected genes',pct_mt:'Mitochondrial counts (%)'};
const config = {responsive:true,displaylogo:false,modeBarButtonsToRemove:['lasso2d','select2d'],toImageButtonOptions:{format:'png',scale:2}};
let data, selectedCell = null, umapReady = false, dotReady = false, viewRevision = 0;
let umapQueue = Promise.resolve(), dotQueue = Promise.resolve();
function option(select, value, label = value) {const item = document.createElement('option');item.value=value;item.textContent=label;select.append(item);}
function el(tag, text, cls) {const node=document.createElement(tag);if(text!==undefined)node.textContent=text;if(cls)node.className=cls;return node;}
function validate(d) {
  const n=d.summary.n_cells;
  if(!Number.isInteger(n)||n<=0)throw Error('Invalid cell count.');
  for(const key of ['barcode','umap_x','umap_y','cell_type','total_counts','n_genes','pct_mt','leiden_06','leiden_08'])if(!Array.isArray(d.cells[key])||d.cells[key].length!==n)throw Error(`Invalid cell array: ${key}`);
  for(const key of ['umap_x','umap_y','total_counts','n_genes','pct_mt'])if(!d.cells[key].every(Number.isFinite))throw Error(`Non-finite values in ${key}`);
  for(const [gene, values] of Object.entries(d.expression))if(values.length!==n||!values.every(v=>Number.isFinite(v)&&v>=0))throw Error(`Invalid expression array: ${gene}`);
  if(!Object.keys(d.expression).length)throw Error('No marker genes available.');
  if(d.composition.reduce((sum,p)=>sum+p.n_cells,0)!==n)throw Error('Cell composition does not match the dataset.');
  if(new Set(d.cells.barcode).size!==n)throw Error('Duplicate barcodes.');
  for(const p of d.composition)if(d.cells.cell_type.filter(t=>t===p.cell_type).length!==p.n_cells)throw Error(`Inconsistent composition: ${p.cell_type}`);
}
function showError(error){console.error(error);$('status').hidden=false;$('status').classList.add('error');$('status').textContent=`Unable to render dashboard: ${error.message}. Check dashboard.json and the browser console.`;}
function makeLayout(){return {paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{family:'Arial, sans-serif',color:'#29414d',size:12},margin:{l:50,r:24,t:22,b:45},hovermode:'closest',dragmode:'pan',xaxis:{title:{text:'UMAP 1'},showgrid:false,zeroline:false,showticklabels:false,showline:true,linecolor:'#cdd8da'},yaxis:{title:{text:'UMAP 2'},showgrid:false,zeroline:false,showticklabels:false,showline:true,linecolor:'#cdd8da',scaleanchor:'x',scaleratio:1},showlegend:false,uirevision:`umap-${viewRevision}`};}
function custom(i, expression){const c=data.cells;return [i,c.barcode[i],c.cell_type[i],c.total_counts[i],c.n_genes[i],c.pct_mt[i],c.leiden_06[i],c.leiden_08[i],expression===undefined?null:expression[i]];}
const hoverBase='<b>%{customdata[2]}</b><br>Barcode: %{customdata[1]}<br>UMIs: %{customdata[3]:,}<br>Genes: %{customdata[4]:,}<br>MT: %{customdata[5]:.2f}%<br>Leiden 0.6: %{customdata[6]}<br>Leiden 0.8: %{customdata[7]}';
function trace(indices, marker, name, extraHover='', expression){const c=data.cells;return {type:'scattergl',mode:'markers',name,x:indices.map(i=>c.umap_x[i]),y:indices.map(i=>c.umap_y[i]),customdata:indices.map(i=>custom(i,expression)),marker,hovertemplate:hoverBase+extraHover+'<extra></extra>',showlegend:false};}
function updateUmap(){
  // Queue redraws to avoid races when controls are changed quickly.
  const mode=$('mode').value, population=$('population').value, gene=$('gene').value;
  $('gene-control').hidden=mode!=='gene';
  updateCompositionSelection();
  umapQueue=umapQueue.catch(()=>{}).then(async()=>{
    const c=data.cells, all=c.barcode.map((_,i)=>i), active=all.filter(i=>population==='all'||c.cell_type[i]===population), inactive=all.filter(i=>population!=='all'&&c.cell_type[i]!==population), traces=[];
    if(inactive.length)traces.push(trace(inactive,{size:5,color:'#cdd5d7',opacity:.28},'Other populations'));
    if(mode==='type'||mode.startsWith('leiden_')){
      const values=mode==='type'?c.cell_type:c[mode];
      const labels=mode==='type'?data.composition.map(p=>p.cell_type):[...new Set(values)].sort((a,b)=>Number(a)-Number(b));
      for(const label of labels){const indices=active.filter(i=>values[i]===label);if(!indices.length)continue;const color=mode==='type'?data.colors[label]:CLUSTER_COLORS[Number(label)%CLUSTER_COLORS.length];traces.push(trace(indices,{size:6,color,opacity:.85},mode==='type'?label:`Cluster ${label}`));}
      if(mode.startsWith('leiden_')){for(const t of traces)t.showlegend=t.name!=='Other populations';}
      $('plot-note').textContent=mode==='type'?'Hover over a cell for its barcode and quality metrics. Click to inspect its cell-level data.':'The UMAP coordinates remain fixed; only the Leiden cluster assignments change.';
    }else{
      const values=mode==='gene'?data.expression[gene]:c[mode];
      const label=mode==='gene'?`${gene} · log1p`:QC_LABELS[mode];
      // Draw low values first; retain a global scale even when highlighting a subset.
      active.sort((a,b)=>values[a]-values[b]);
      const max=Math.max(...values), min=0;
      traces.push(trace(active,{size:6,color:active.map(i=>values[i]),colorscale:mode==='gene'?[[0,'#e1e6e7'],[.01,'#dddfe3'],[.25,'#9583b5'],[.55,'#664199'],[.8,'#be4569'],[1,'#e98e35']]:'Viridis',cmin:min,cmax:max||1,showscale:true,colorbar:{title:{text:label,side:'right'},thickness:13,len:.75},opacity:.9},label,mode==='gene'?'<br>Expression: %{customdata[8]:.3f}':'',mode==='gene'?values:undefined));
      $('plot-note').textContent=mode==='gene'?`${gene}: log1p of library-size-normalized counts (target 10,000). Zero indicates no detected UMI; scale is gene-specific and fixed across population filters.`:'Quality metrics calculated on the retained count matrix before expression normalization.';
    }
    const layout=makeLayout();if(mode.startsWith('leiden_')){layout.showlegend=true;layout.legend={orientation:'h',y:-.13,font:{size:10}};layout.margin.b=80;}
    await Plotly.react($('umap'),traces,layout,config);
    if(!umapReady){$('umap').on('plotly_click',event=>{const i=event.points[0]?.customdata?.[0];if(Number.isInteger(i)){selectedCell=i;renderCell();}});umapReady=true;}
    if(selectedCell!==null)renderCell();
  }).catch(showError);
  return umapQueue;
}
function updateCompositionSelection(){for(const button of $('composition').querySelectorAll('button'))button.setAttribute('aria-pressed',String(button.dataset.population===$('population').value));}
function renderCell(){const i=selectedCell,c=data.cells,box=$('cell-info');box.replaceChildren(el('strong',c.cell_type[i]),el('div',c.barcode[i],'cell-barcode'));const dl=el('dl');const pairs=[['UMI counts',number(c.total_counts[i])],['Detected genes',number(c.n_genes[i])],['Mitochondrial counts',`${fixed(c.pct_mt[i])}%`],['Leiden 0.6 / 0.8',`${c.leiden_06[i]} / ${c.leiden_08[i]}`]];if($('mode').value==='gene'){const g=$('gene').value;pairs.push([`${g} (log1p)`,fixed(data.expression[g][i],3)]);}for(const [k,v] of pairs)dl.append(el('dt',k),el('dd',v));box.append(dl);}
function renderComposition(){const target=$('composition');target.replaceChildren();for(const p of data.composition){const button=el('button',undefined,'composition-row');button.type='button';button.dataset.population=p.cell_type;button.setAttribute('aria-pressed','false');const line=el('span',undefined,'composition-label'),swatch=el('span',undefined,'swatch');swatch.style.background=p.color;line.append(swatch,el('span',p.cell_type,'name'),el('span',`${fixed(p.percentage,1)}%`,'value'));const track=el('span',undefined,'bar-track'),bar=el('span',undefined,'bar-fill');bar.style.width=`${p.percentage}%`;bar.style.background=p.color;track.append(bar);button.append(line,track);button.title=`${number(p.n_cells)} cells`;button.addEventListener('click',()=>{$('population').value=$('population').value===p.cell_type?'all':p.cell_type;updateUmap();});target.append(button);}}
function jumpGene(gene){if(!Object.hasOwn(data.expression,gene))return;$('mode').value='gene';$('gene').value=gene;$('population').value='all';updateUmap();$('explorer').scrollIntoView();}
function renderAnnotation(){const target=$('annotation-table');target.replaceChildren();const groups=[...new Set(data.cells.leiden_06)].sort((a,b)=>Number(a)-Number(b));for(const cluster of groups){const types=[...new Set(data.cells.cell_type.filter((_,i)=>data.cells.leiden_06[i]===cluster))];for(const type of types){const n=data.cells.cell_type.filter((t,i)=>t===type&&data.cells.leiden_06[i]===cluster).length;const tr=el('tr');tr.append(el('td',cluster),el('td',type),el('td',number(n)));const td=el('td');for(const gene of (EVIDENCE[type]||[])){if(Object.hasOwn(data.expression,gene)){const button=el('button',gene,'gene-link');button.type='button';button.addEventListener('click',()=>jumpGene(gene));td.append(button);}else{td.append(el('span',`${gene} `));}}tr.append(td);target.append(tr);}}}
function updateDotplot(){const group=$('marker-group').value;dotQueue=dotQueue.catch(()=>{}).then(async()=>{const genes=group==='all'?Object.keys(data.expression):data.marker_panel[group].filter(g=>Object.hasOwn(data.expression,g));const order=data.composition.map(p=>p.cell_type);const records=data.marker_statistics.filter(p=>genes.includes(p.gene));const colorMax=Math.max(...data.marker_statistics.map(p=>p.mean_expression))||1;const plot=$('dotplot');plot.style.minWidth=`${Math.max(620,genes.length*23+280)}px`;const trace={type:'scatter',mode:'markers',x:records.map(p=>p.gene),y:records.map(p=>p.cell_type),customdata:records.map(p=>[p.gene,p.cell_type,p.fraction_expressing,p.mean_expression]),marker:{size:records.map(p=>p.fraction_expressing),sizemode:'area',sizeref:2*100/(22**2),sizemin:0,color:records.map(p=>p.mean_expression),colorscale:'Reds',cmin:0,cmax:colorMax,showscale:true,colorbar:{title:{text:'Mean log1p<br>expression'},thickness:12,len:.65},line:{width:0}},hovertemplate:'<b>%{customdata[0]}</b><br>%{customdata[1]}<br>Detected: %{customdata[2]:.1f}%<br>Mean log1p: %{customdata[3]:.3f}<extra></extra>'};const layout={paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{size:11,color:'#29414d'},margin:{l:190,r:95,t:20,b:85},xaxis:{categoryorder:'array',categoryarray:genes,tickangle:-55,showgrid:false,zeroline:false},yaxis:{categoryorder:'array',categoryarray:order,autorange:'reversed',gridcolor:'#edf1f1',zeroline:false},showlegend:false};await Plotly.react(plot,[trace],layout,config);if(!dotReady){plot.on('plotly_click',event=>{const gene=event.points[0]?.customdata?.[0];if(gene)jumpGene(gene);});dotReady=true;}}).catch(showError);return dotQueue;}
async function init(){try{if(typeof Plotly==='undefined')throw Error('Plotly.js could not be loaded');const res=await fetch('data/dashboard.json');if(!res.ok)throw Error(`Data request returned HTTP ${res.status}`);data=await res.json();validate(data);const s=data.summary;$('metric-cells').textContent=number(s.n_cells);$('metric-types').textContent=number(s.n_cell_types);$('metric-genes').textContent=number(s.n_genes);$('metric-hvg').textContent=number(s.n_hvgs);$('rare-dc').textContent=number(data.composition.find(p=>p.cell_type==='Dendritic cells (cDC2-like)')?.n_cells||0);$('rare-platelets').textContent=number(data.composition.find(p=>p.cell_type==='Platelets')?.n_cells||0);for(const p of data.composition)option($('population'),p.cell_type);for(const gene of Object.keys(data.expression))option($('gene'),gene);if(Object.hasOwn(data.expression,'CD79A'))$('gene').value='CD79A';for(const [group,genes] of Object.entries(data.marker_panel))if(genes.length)option($('marker-group'),group);renderComposition();renderAnnotation();for(const id of ['mode','gene','population'])$(id).addEventListener('change',updateUmap);$('marker-group').addEventListener('change',updateDotplot);$('reset').addEventListener('click',()=>{viewRevision++;$('mode').value='type';$('population').value='all';selectedCell=null;$('cell-info').textContent='Click a point to view its cell-level data.';updateUmap();});for(const button of document.querySelectorAll('.gene-jump'))button.addEventListener('click',()=>jumpGene(button.dataset.gene));$('show-resolution').addEventListener('click',()=>{$('mode').value='leiden_08';$('population').value='all';updateUmap();$('explorer').scrollIntoView();});$('status').textContent=`Analysis data loaded · ${number(s.n_cells)} cells · ${Object.keys(data.expression).length} available markers`;await Promise.all([updateUmap(),updateDotplot()]);}catch(error){showError(error);}}
document.addEventListener('DOMContentLoaded',init);
