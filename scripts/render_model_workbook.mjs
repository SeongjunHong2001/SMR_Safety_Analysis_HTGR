// Render export_model.py output. Requires @oai/artifact-tool in --dependencies or output/node_modules.
import fs from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { createRequire } from 'node:module';
import os from 'node:os';
import {execFileSync} from 'node:child_process';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const args = process.argv.slice(2);
const option = (key, fallback) => args.includes(key) ? args[args.indexOf(key)+1] : fallback;
const work = path.resolve(option('--work-dir', path.join(root,'outputs/model_atlas')));
const input = path.resolve(option('--input', path.join(work,'model_atlas.json')));
const output = path.resolve(option('--output', path.join(root,'docs/model_atlas/HTGR_모델_노드_수식_연결.xlsx')));
let defaultDeps=work;
try { await fs.access(path.join(work,'node_modules/@oai/artifact-tool')); }
catch { defaultDeps=path.join(os.homedir(),'.cache/codex-runtimes/codex-primary-runtime/dependencies/node'); }
const deps = path.resolve(option('--dependencies', defaultDeps));
const require = createRequire(path.join(deps,'artifact-loader.cjs'));
const {Workbook, SpreadsheetFile} = await import(pathToFileURL(require.resolve('@oai/artifact-tool')));
const data = JSON.parse(await fs.readFile(input,'utf8'));
// Refuse stale input, including changed equation descriptions and extractor.
const {createHash} = await import('node:crypto');
for (const [rel,hash] of Object.entries(data.sources)) {
  const current = createHash('sha256').update(await fs.readFile(path.join(root,rel))).digest('hex');
  if (current !== hash) throw new Error(`Source changed; rerun export_model.py: ${rel}`);
}
await fs.mkdir(work,{recursive:true});
const wb = Workbook.create();
const names = ['계통도','노드','계산 격자','변수','수식','연결','점검'];
const sheets = Object.fromEntries(names.map(name=>[name,wb.worksheets.add(name)]));
const ink='#17324D', blue='#244D73', muted='#526477', pale='#ECF2F8', amber='#FFF3CD';
const font='Arial';
function col(i) { let out=''; for(i++;i;i=Math.floor((i-1)/26)) out=String.fromCharCode(65+(i-1)%26)+out; return out; }
const nativeLinks=[];
function setLink(sheet,cell,targetSheet,row,label) {
  sheets[sheet].getRange(cell).values=[[label]];
  sheets[sheet].getRange(cell).format.font={name:font,size:10,color:blue,underline:'single'};
  nativeLinks.push({sheet,cell,targetSheet,row,label});
}
const clean = value => value===undefined || value===null ? null : typeof value==='object' ? JSON.stringify(value) : value;
const displayLen = s => [...String(s??'')].reduce((n,c)=>n+(/[\u1100-\uffff]/.test(c)?1.8:1),0);
function table(name, title, note, rows, columns, {rowHeight=30}={}) {
  const sh=sheets[name];
  const last=col(columns.length-1), end=rows.length+5;
  sh.showGridLines=false;
  sh.getRange(`A1:${last}${end}`).format.font={name:font,size:10,color:ink};
  sh.getRange('A2').values=[[title]];
  sh.getRange('A2').format.font={name:font,size:14,bold:true,color:ink};
  sh.getRange('A3:D3').merge();
  sh.getRange('A3').values=[[note]];
  sh.getRange('A3:D3').format={font:{name:font,size:10,color:muted},rowHeight:38,wrapText:true,horizontalAlignment:'left'};
  sh.getRange(`A5:${last}5`).values=[columns.map(c=>c[1])];
  if(rows.length) sh.getRange(`A6:${last}${end}`).values=rows.map(r=>columns.map(c=>clean(r[c[0]])));
  const t=sh.tables.add(`A5:${last}${end}`,true,`Atlas_${names.indexOf(name)}`);
  t.style='TableStyleMedium2';
  sh.getRange(`A5:${last}5`).format={fill:ink,font:{name:font,size:10,bold:true,color:'#FFFFFF'},rowHeight:28,horizontalAlignment:'center',verticalAlignment:'center'};
  sh.getRange(`A6:${last}${end}`).format={rowHeight,verticalAlignment:'center',wrapText:true};
  for(let i=0;i<columns.length;i++) {
    const range=sh.getRange(`${col(i)}1:${col(i)}${end}`);
    range.format.columnWidth=columns[i][2];
    if(columns[i][3]) sh.getRange(`${col(i)}6:${col(i)}${end}`).setNumberFormat(columns[i][3]);
  }
  // Fit only populated body rows. Long references stay readable through wrapping and scroll.
  for(let i=0;i<rows.length;i++) {
    const lines=Math.max(1,...columns.map((c,j)=> Math.ceil(displayLen(rows[i][c[0]])/Math.max(c[2]-2,8))));
    sh.getRange(`A${i+6}:${last}${i+6}`).format.rowHeight=Math.max(rowHeight,Math.min(420,lines*15+8));
  }
  sh.freezePanes.freezeRows(5);
  sh.freezePanes.freezeColumns(2);
  return {sheet:sh,rows,end,columns};
}

const nodeRows=new Map(data.nodes.map((n,i)=>[n.ID,i+6]));
const gridRows=new Map(data.grid.map((g,i)=>[g.ID,i+6]));
const defRows=new Map(data.equations.filter(e=>e.record_type==='공통식').map((e,i)=>[e.ID,i+6]));
const first=(rows,test)=>{const i=rows.findIndex(test); return i<0?null:i+6;};
const node=table('노드','노드와 열구조체','번호 노드 25개 · 열구조체 14개 · 전역 p_sys 1개. 상태 없는 경계·단열도 포함.',data.nodes,[
  ['ID','노드 ID',12],['name','이름',27],['kind','구분',12],['core_benchmark','노심 단독',18],['system_loop','폐루프',18],
  ['instance','코드 인스턴스',30],['model','모델·처리',44],['cell_count','셀 수',10,'0'],
  ['grid_link','격자',12],['var_link','변수',12],['eq_link','수식',12],['config','설정 경로',60],['geometry','형상·설정',100],
]);
for(let i=0;i<data.nodes.length;i++) {
  const n=data.nodes[i], r=i+6;
  const gr=first(data.grid,g=>g.node===n.ID || g.related_node===n.ID);
  const vr=first(data.variables,v=>v.node===n.ID);
  const er=first(data.equations,e=>e.record_type==='residual' && (e.target===n.ID || data.grid.some(g=>g.node===n.ID && g.ID===e.target)));
  if(gr) setLink('노드',`I${r}`,'계산 격자',gr,'격자 보기');
  if(vr) setLink('노드',`J${r}`,'변수',vr,'변수 보기');
  if(er) setLink('노드',`K${r}`,'수식',er,'residual 보기');
}
for(const c of ['D','E']) node.sheet.getRange(`${c}6:${c}${node.end}`).conditionalFormats.add('containsText',{text:'미구현',format:{fill:amber,font:{color:'#875800'}}});

const grid=table('계산 격자','계산 셀과 면','셀·면 번호는 코드와 같은 0부터 시작. 유량 면은 체적 없음. 연료 10개 배열의 번호와 축 17셀 번호는 다름.',data.grid,[
  ['ID','셀·면 ID',45],['node','노드 ID',12],['kind','구분',14],['index','축·면 번호',12,'0'],['instance','코드 인스턴스',33],
  ['z_from_m','시작 고도 (m)',16,'0.0000'],['z_to_m','끝 고도 (m)',16,'0.0000'],['volume_m3','체적 (m³)',15,'0.000000'],
  ['area_m2','유로 면적 (m²)',17,'0.000000'],['Dh_m','수력직경 (m)',16,'0.000000'],['r_inner_m','내반경 (m)',16,'0.0000'],['r_outer_m','외반경 (m)',16,'0.0000'],
  ['material','재료',23],['region','축 영역',30],['state','주 상태 키',50],['note','설명',55],
  ['related_node','함께 표현한 열구조체',25],
]);

const vars=table('변수','상태·출력·물성·입력','조건·정상/과도·노드·구분으로 필터. 초기값은 솔버 추정값이며 정상해가 아님. 빈 값은 수치 미수록, 미정 입력은 null.',data.variables,[
  ['condition','조건',20],['phase','모드',10],['node','노드 ID',12],['kind','분류',15],['ID','코드 변수·입력 키',57],
  ['description','의미',42],['unit','단위',20],['initial','초기 추정·설정값',25],['index','y 인덱스',12,'0'],
  ['cell','셀·면 ID',50],['reference','계산·별칭 참조',65],['source','코드·설정 출처',80],['note','설명',62],
]);
vars.sheet.getRange(`D6:D${vars.end}`).conditionalFormats.add('containsText',{text:'미정',format:{fill:amber,font:{color:'#875800'}}});

const eq=table('수식','공통 수식과 노드별 residual',`앞 ${defRows.size}행은 공통식. 이후 실제 residual 1,655행. 상태 참조는 주요 stencil·연관 상태이며 Jacobian 의존성 전체를 확정한 표가 아님.`,data.equations,[
  ['record_type','구분',12],['ID','수식·residual ID',56],['name','식 이름',27],['expression','공통 수식',95],['definition_link','공통식 이동',16],
  ['condition','조건',20],['phase','모드',10],['target','노드·셀·접속',48],['unit','residual 단위',18],['scale','residual 척도',17,'0.000E+00'],
  ['state_refs','주요 상태 참조',110],['note','조건·부호·한계',95],['source','구현 위치',65],
]);
for(let i=0;i<data.equations.length;i++) {
  const e=data.equations[i];
  if(e.equation_id) setLink('수식',`E${i+6}`,'수식',defRows.get(e.equation_id),e.equation_id);
}

const conn=table('연결','유체·열 연결','설계 연결, 코드 접속, 유체 내부, 고체 전도, 대류, 축격자 매핑을 구분한다. W·share는 계수이며 고정 열전달률이 아님.',data.connections,[
  ['ID','연결 ID',44],['kind','경로 종류',22],['condition','조건',20],['phase','모드',10],['from_id','시작 노드·셀',52],['to_id','끝 노드·셀',52],
  ['equation_id','적용 수식',25],['state_a','시작 상태·포트',80],['state_b','끝 상태·포트',80],['coefficient','K 증분·W·share',22,'0.000000'],
  ['note','부호·처리·정의',85],['source','출처',65],
]);

const check=table('점검','추출 점검과 입력 지문','구조 목록의 누락·중복과 수 일치 검사. 해석 결과의 정확도·물리 검증과 구분한다.',data.checks,[
  ['check','검사',46],['actual','추출값',18,'0.000000'],['expected','비교값',18,'0.000000'],['result','결과',14],['note','설명',90],
]);
for(let i=0;i<data.checks.length;i++) if(data.checks[i].result==='일치') {
  const r=i+6; check.sheet.getRange(`D${r}`).formulas=[[`=IF(ABS(B${r}-C${r})<0.00000001,"일치","불일치")`]];
  if(data.checks[i].check!=='동적 He 체적') check.sheet.getRange(`B${r}:C${r}`).setNumberFormat('0');
}
let cr=check.end+4;
check.sheet.getRange(`A${cr}:C${cr}`).values=[['코드·입력 파일','SHA-256','추출 시각 (UTC)']];
check.sheet.getRange(`A${cr}:C${cr}`).format={fill:ink,font:{name:font,color:'#FFFFFF',bold:true},rowHeight:28};
const sources=Object.entries(data.sources).map(([p,h])=>[p,h,data.generated_utc]);
check.sheet.getRange(`A${cr+1}:C${cr+sources.length}`).values=sources;
check.sheet.getRange(`A${cr+1}:C${cr+sources.length}`).format={rowHeight:48,wrapText:true,font:{name:font,size:10},verticalAlignment:'center'};
check.sheet.getRange(`B${cr+1}:B${cr+sources.length}`).format.rowHeight=58;
check.sheet.getRange(`D6:D${check.end}`).conditionalFormats.add('containsText',{text:'불일치',format:{fill:'#FCE4E4',font:{color:'#9C2020',bold:true}}});

const map=sheets['계통도'];
map.showGridLines=false;
map.tabColor=ink;
map.getRange('A1:Y70').format={font:{name:font,size:10,color:ink},rowHeight:22,verticalAlignment:'center'};
map.getRange('A1:Y70').format.columnWidth=8;
map.getRange('B2').values=[['HTGR 모델 노드·수식·연결']];
map.getRange('B2').format.font={name:font,size:14,bold:true,color:ink};
map.getRange('B4:D4').merge(); map.getRange('B4').values=[['230']];
map.getRange('B4:D4').format={fill:'#FFF3CD',borders:{preset:'outside',style:'thin',color:'#C7A855'}};
map.getRange('B4').dataValidation={rule:{type:'list',values:data.nodes.map(n=>n.ID)}};
map.getRange('F4:N4').merge();
map.getRange('F4').formulas=[[`=VLOOKUP(B4,'노드'!A6:M45,2,FALSE)`]];
map.getRange('P4:T4').merge(); map.getRange('P4').values=[['선택 노드 상세']];
nativeLinks.push({sheet:'계통도',cell:'P4',label:'선택 노드 상세',formula:'=HYPERLINK("#\'노드\'!A"&(MATCH(B4,\'노드\'!A6:A45,0)+5),"선택 노드 상세")'});
map.getRange('B6:X6').merge(); map.getRange('B6').values=[['노란 칸에서 노드를 선택하거나 아래 상자를 누르면 상세 표로 이동합니다. 표의 필터로 조건·모드·노드를 좁힙니다.']];
map.getRange('B7:X7').merge(); map.getRange('B7').values=[['파랑: S0 유체 경로   회색: S0 미사용/미구현   주황: 열구조체·고정 열경계. 선은 기준 방향이며 역류를 제한하지 않습니다.']];
function box(start,end,nid,label,fill=pale) {
  map.getRange(`${start}:${end}`).merge();
  const range=map.getRange(`${start}:${end}`);
  range.format={fill,borders:{preset:'outside',style:'thin',color:'#9FB2C5'},wrapText:true,horizontalAlignment:'center',verticalAlignment:'center'};
  setLink('계통도',start,'노드',nodeRows.get(nid),nid+' '+label);
}
function caption(range,value){map.getRange(range).merge();map.getRange(range.split(':')[0]).values=[[value]];map.getRange(range).format.wrapText=true;}
const positions=[['B10','D12','100','순환기'],['F10','H12','110','토출 플레넘'],['J10','L12','120','저온 환형부'],['N10','P12','130','RV 입구'],['R10','T12','140','riser'],['V10','X12','150','상부 플레넘'],
  ['R17','T19','230','하부 플레넘'],['N17','P19','240','hot duct'],['J17','L19','300','SG 입구'],['F17','H19','310','SG FSH'],['B17','D19','320','SG EES'],
  ['B24','D26','330','SG 출구'],['F24','H26','340','SG 상승부'],['J24','L26','350','순환기 입구']];
for(const p of positions) box(...p);
for(const [cell,glyph] of [['E11','→'],['I11','→'],['M11','→'],['Q11','→'],['U11','→'],['Q18','←'],['M18','←'],['I18','←'],['E18','←'],['C21','↓'],['E25','→'],['I25','→']]) map.getRange(cell).values=[[glyph]];
box('V15','X16','200','평균 유로');box('V18','X19','210','고온 유로');box('V21','X22','220','우회 유로');
caption('V13:X14','150 → 병렬 3유로');caption('R20:T22','200/210/220 → 230');
caption('N24:X26','350 → 100 으로 폐루프 복귀. 노심 단독 조건은 130 입구와 230 출구에서 영역을 자릅니다.');
caption('B29:X30','열경로: 컴팩트 → 블록 → He. 반사체·배럴 ↔ riser ↔ RPV → RCCS. SG He → 고정 수온.');
for(const [a,b,id,label] of [['B32','F34','HS-01','평균 기둥'],['H32','L34','HS-02','고온 기둥'],['N32','R34','HS-03','내측 반사체'],['T32','X34','HS-04','외측 반사체'],
  ['B36','F38','HS-05','영구 반사체'],['H36','L38','HS-06','배럴'],['N36','R38','HS-07','RPV 측벽'],['T36','X38','HS-08','비연료 블록'],
  ['B40','F42','930','RCCS 고정 경계'],['H40','L42','500','SG 고정 수온']]) box(a,b,id,label,'#FFF0DF');
caption('B45:X46','S0 미구현·영역 밖: SCS, 급수·증기 유로, 헤드·덕트 벽·상세 SG 열구조체. 각 노드의 처리 상태는 노드 표를 따릅니다.');
for(const [i,id] of ['400','410','420','900','910','920','HS-09','HS-10','HS-11','HS-12','HS-13','HS-14'].entries()) {
  const r=48+Math.floor(i/4)*4, c=1+(i%4)*6;
  box(`${col(c)}${r}`,`${col(c+4)}${r+2}`,id,data.nodes.find(n=>n.ID===id).name,'#F1F2F4');
}
caption('B61:X62','GLOBAL p_sys는 공유 상태이며 별도 체적 노드가 아닙니다. 유체 면·포트·열경계도 체적·축열을 중복 계상하지 않습니다.');
caption('B64:X65','재생성: python -B scripts/export_model.py → node scripts/render_model_workbook.mjs. 추출 시점의 구조·초기 추정값을 기록하며 해석 결과는 수록하지 않습니다.');
caption('B67:X68',`추출 UTC ${data.generated_utc} · 입력·코드 지문은 점검 시트에 있습니다.`);

map.getRange('B4').values=[['HS-07']];
wb.recalculate();
if(map.getRange('F4').values[0][0]!==data.nodes.find(n=>n.ID==='HS-07').name) throw new Error('Node selector did not update');
map.getRange('B4').values=[['230']];
wb.recalculate();
const errors=await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!|#NULL!|#N/A',options:{useRegex:true,maxResults:30},maxChars:3000});
console.log(errors.ndjson);
console.log((await wb.inspect({kind:'region',sheetId:'계통도',range:'B4:T4',maxChars:1800})).ndjson);
const xlsx=await SpreadsheetFile.exportXlsx(wb);
await fs.mkdir(path.dirname(output),{recursive:true});
await xlsx.save(output);
await fs.writeFile(path.join(work,'native_links.json'),JSON.stringify(nativeLinks));
execFileSync(option('--python','python'),['-B',path.join(root,'scripts/finalize_model_workbook.py'),output,path.join(work,'native_links.json')],{stdio:'inherit'});
console.log('saved '+output);
await fs.writeFile(path.join(path.dirname(output),'workbook_manifest.json'),JSON.stringify({
  document:path.relative(root,output).replaceAll('\\','/'),
  document_sha256:createHash('sha256').update(await fs.readFile(output)).digest('hex'),
  generated_utc:data.generated_utc,sources:data.sources,counts:data.counts
},null,2));
for(const [sheetName,range,label] of [
  ['계통도','A1:Y43','map'],['계통도','A44:Y68','map-extension'],['노드','A1:H12','nodes'],
  ['계산 격자','A1:J12','grid'],['변수','A1:I12','variables'],['수식','A1:E12','equations'],
  ['수식','F49:M54','residuals'],['연결','A1:G12','connections'],['점검','A1:E18','checks'],
]) {
  const png=await wb.render({sheetName,range,scale:1,format:'png'});
  await fs.writeFile(path.join(work,`preview-${label}.png`),new Uint8Array(await png.arrayBuffer()));
}
await fs.writeFile(path.join(work,'workbook_summary.json'),JSON.stringify({output,sheets:names,counts:data.counts,generated_utc:data.generated_utc},null,2));
