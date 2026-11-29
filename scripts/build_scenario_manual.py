"""Build the English scenario input manual with the bundled document runtime."""
from pathlib import Path
import hashlib
import json

from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'docs/scenario_manual'
EXAMPLE = OUT / 'input_example.yaml'
doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Inches(8.5), Inches(11)
sec.top_margin = sec.bottom_margin = Inches(.8)
sec.left_margin = sec.right_margin = Inches(.9)
sec.header_distance = sec.footer_distance = Inches(.35)
sec.different_first_page_header_footer = True
for name in ('Normal', 'Title', 'Subtitle', 'Heading 1', 'Heading 2', 'Header', 'Footer', 'Caption'):
    st = doc.styles[name]
    st.font.name = 'Times New Roman'
    st.font.color.rgb = RGBColor(0, 0, 0)
    st.font.size = Pt(11)
    st.paragraph_format.space_after = Pt(6)
    st.paragraph_format.line_spacing = 1.08
    for border in st.element.xpath('.//w:pBdr'):
        border.getparent().remove(border)
    for fonts in st.element.xpath('.//w:rFonts'):
        for key in ('asciiTheme', 'hAnsiTheme', 'eastAsiaTheme', 'cstheme'):
            fonts.attrib.pop(qn('w:' + key), None)
doc.styles['Title'].font.size = Pt(25)
doc.styles['Heading 1'].font.name = 'Arial'
doc.styles['Heading 1'].font.size = Pt(14)
doc.styles['Heading 1'].paragraph_format.space_after = Pt(12)
doc.styles['Heading 2'].font.size = Pt(12)
doc.styles['Heading 2'].font.bold = True
doc.styles['Heading 2'].paragraph_format.space_before = Pt(10)
code_style = doc.styles.add_style('Input Code', 1)
code_style.font.name = 'Consolas'
code_style.font.size = Pt(9)
code_style.font.color.rgb = RGBColor(0, 0, 0)
code_style.paragraph_format.line_spacing = Pt(11)
code_style.paragraph_format.space_after = Pt(0)
code_style.paragraph_format.left_indent = Inches(.06)
code_style.paragraph_format.keep_together = True
header = sec.header.paragraphs[0]
header.text = 'HAMSTER Scenario Input and Execution Manual'
header.style = doc.styles['Header']
header.runs[0].font.size = Pt(9)
footer = sec.footer.paragraphs[0]
footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
run = footer.add_run('HAMSTER UM 2026 01    Revision 2    ')
run.font.size = Pt(9)
field = OxmlElement('w:fldSimple'); field.set(qn('w:instr'), 'PAGE')
footer._p.append(field)
doc.core_properties.title = 'HAMSTER Scenario Input and Execution Manual'
doc.core_properties.subject = 'Inline input tables and transient scenario execution'
doc.core_properties.author = 'HTGR Project'
doc.core_properties.keywords = 'HAMSTER HTGR scenario YAML manual'


def p(text='', style=None):
    return doc.add_paragraph(text, style)


def chapter(title):
    doc.add_page_break()
    if title == 'Contents' or title.endswith('Continued'):
        heading = p(title)
        heading.paragraph_format.space_after = Pt(12)
        heading.paragraph_format.keep_with_next = True
        heading.runs[0].font.name = 'Arial'
        heading.runs[0].font.size = Pt(14)
        heading.runs[0].font.bold = True
    else:
        doc.add_heading(title, 1)


def code(text):
    for line in text.strip('\n').splitlines():
        p(line, 'Input Code')
    p().paragraph_format.space_after = Pt(2)


def table(headers, rows, widths):
    t = doc.add_table(rows=1, cols=len(headers))
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    for i, width in enumerate(widths):
        t.columns[i].width = Inches(width)
    for i, title in enumerate(headers):
        t.rows[0].cells[i].text = title
    for row in rows:
        cells = t.add_row().cells
        for i, value in enumerate(row):
            cells[i].text = str(value)
    for ri, row in enumerate(t.rows):
        pr = row._tr.get_or_add_trPr()
        pr.append(OxmlElement('w:cantSplit'))
        if ri == 0:
            pr.append(OxmlElement('w:tblHeader'))
        for ci, cell in enumerate(row.cells):
            cell.width = Inches(widths[ci])
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            props = cell._tc.get_or_add_tcPr()
            margins = OxmlElement('w:tcMar')
            for side in ('top', 'bottom', 'left', 'right'):
                item = OxmlElement('w:' + side)
                item.set(qn('w:w'), '85'); item.set(qn('w:type'), 'dxa'); margins.append(item)
            props.append(margins)
            borders = OxmlElement('w:tcBorders')
            for side in ('top', 'bottom', 'left', 'right'):
                item = OxmlElement('w:' + side)
                for key, value in {'val': 'single', 'sz': '4', 'color': 'D9D9D9'}.items():
                    item.set(qn('w:' + key), value)
                borders.append(item)
            props.append(borders)
            shade = OxmlElement('w:shd')
            shade.set(qn('w:fill'), '404040' if ri == 0 else 'F2F2F2' if ri % 2 == 0 else 'FFFFFF')
            props.append(shade)
            for para in cell.paragraphs:
                para.paragraph_format.space_after = Pt(2)
                para.paragraph_format.line_spacing = 1.0
                for r in para.runs:
                    r.font.size = Pt(10)
                    r.font.bold = ri == 0
                    r.font.color.rgb = RGBColor(255,255,255) if ri == 0 else RGBColor(0,0,0)
    p().paragraph_format.space_after = Pt(2)
    return t


def steps(items):
    for i, text in enumerate(items, 1):
        para = p(f'{i}. {text}')
        para.paragraph_format.left_indent = Inches(.2)
        para.paragraph_format.first_line_indent = Inches(-.2)


# Cover uses a project identity, not a national-laboratory identity.
p('HAMSTER UM 2026 01').alignment = WD_ALIGN_PARAGRAPH.RIGHT
p('Revision 2').alignment = WD_ALIGN_PARAGRAPH.RIGHT
for _ in range(4): p()
p('HAMSTER Scenario Input and Execution Manual', 'Title')
p('Inline time histories and transient calculations', 'Subtitle')
p('November 29 2026')
p('HTGR Project')
p('User documentation for the development working copy')
for _ in range(5): p()
p('High Temperature Gas Cooled Reactor System Simulation')
p('Input preparation   Terminal execution   Result interpretation')
p('This project document adopts technical-report organization from public INL and ORNL publications. '
  'It is not issued, approved, or endorsed by either laboratory. See Section 12.')

chapter('Document Control and Abstract')
table(['Item', 'Value'], [('Document identifier','HAMSTER UM 2026 01'),('Revision','2'),
      ('Issue date','November 29 2026'),('Language','English'),('Status','Development user manual'),
      ('Applies to','The source snapshot recorded in manual_manifest.json')], [1.75,4.95])
p('Abstract', 'Heading 2')
p('This manual explains how to write and execute scenario files for the HAMSTER HTGR system model. '
  'A scenario establishes an initial steady operating point and supplies later changes through embedded time and value tables. '
  'The same input mechanism supports prescribed reactor power and positive prescribed circulator mass flow. '
  'The manual defines units, interpolation, event timing, integration settings, result files, and error diagnostics.')
p('The code first solves and verifies the initial equilibrium, integrates the undisturbed interval, and then continues '
  'the state history through the specified changes. Initial SG heat-transfer coefficients remain fixed in the transient. '
  'Reported checks assess configured numerical and output limits; they do not establish independent physical validation.')
p('Revision record', 'Heading 2')
table(['Revision','Description'], [('1','Initial manual for table inputs and legacy power ramps.'),
      ('2','Step-based progress logging configured only in simulation.yaml.')], [.8,5.9])
p('Conventions', 'Heading 2')
p('SI units are required. Time is measured in seconds from the beginning of the simulation. '
  'Input names are case-sensitive. Commands are run from the project root. Text in monospace is literal input or a command. '
  'A required field has no fallback unless this manual explicitly states a default.')

chapter('Contents')
toc = OxmlElement('w:fldSimple'); toc.set(qn('w:instr'), 'TOC \\o "1-1" \\h \\z \\u')
doc.add_paragraph()._p.append(toc)
p('The contents is a Word field. Update fields after editing this document. Page numbers refer to this edition.')

chapter('1 Purpose and Implementation Scope')
p('Use HAMSTER to compare the response of the current HTGR model to specified operating histories. '
  'Each YAML file is one selectable scenario. Scenario names shown in the terminal are the relative file names, '
  'including their extensions. The user does not add a Python function for each new history.')
table(['Capability','Implemented behavior'],[
 ('Initial state','Steady Newton solution followed by verification with transient equations'),
 ('Table targets','core.power in W; main_circulator.mass_flow in kg/s for closed-loop prescribed-flow models'),
 ('Interpolation','linear, previous, and half_cosine'),
 ('Legacy input','events entries of type power_ramp remain supported'),
 ('Execution','Adaptive BDF integration split at input table knots'),
 ('Results','States and device outputs, commands, metadata, conservation diagnostics, PNG SVG or PDF plots')], [1.4,5.3])
p('The model has two initial calculation domains. core_benchmark uses prescribed inlet flow and temperature with '
  'an outlet pressure boundary. system_loop includes the primary circulator, ducts, core, SG-0 heat sink, and RCCS-0 boundary. '
  'Use system_loop to prescribe circulator flow histories.')
p('Speed-controlled operation, motor torque control, rotor coastdown, valve transients, condition-triggered events, '
  'and feedback controllers are not activated by these input tables. They require the corresponding device models and data. '
  'A prescribed reduction in flow is a forcing experiment and must not be identified as a prediction of pump-trip dynamics.')
p('The common geometry, operation data and properties remain in config/ and data/. '
  'The scenario file contains its own operating condition, solution settings and changing inputs. '
  'It therefore contains the scenario-specific data without duplicating the full physical model library.')

chapter('2 Installation and First Run')
p('Use Python 3.10 or later and install the project requirements. The plotting tools require Matplotlib. '
  'On Windows, run_hamster.cmd opens an interactive console with the HAMSTER startup banner.')
code('python -m pip install -r requirements.txt\npython main.py')
steps(['Open the project folder and double-click run_hamster.cmd, or run python main.py in a terminal.',
       'Choose menu 1 to discover scenario files. Select the file by the number shown in that session.',
       'If the file defines multiple conditions, select one. A single condition is selected automatically.',
       'For a scenario that offers a calibration file, review the prompt. Accepting it applies the existing fingerprint check.',
       'Watch the steady residual and the hold or transient progress. After completion, review the verdict and result menu.',
       'Use menu 3 in the main menu to reopen saved results.'])
p('File numbers can change when files are added or removed. Select by the displayed filename, not by a remembered number. '
  'A draft or invalid file is displayed with its reason and is not launched.')
p('Command-line execution', 'Heading 2')
code('python main.py --scenario power_table_linear.yaml \\\n  --condition system_loop \\\n  --calibration config/calibration/s0_pressure_loss_K.yaml \\\n  --output-dir output/results/my_table_run')
p('The backslash continuations above are for shells that support them. On Windows, enter the command as one line, '
  'or use the continuation convention of the selected shell. The command-line output directory is reused if specified again; '
  'the terminal menu instead creates a unique directory for each run.')

chapter('3 Scenario Files and Initial Conditions')
p('The catalog searches config/scenarios/ recursively for .yaml and .yml. Files inside drafts/, files marked draft or disabled, '
  'and unsupported definitions remain visible with an explanation. File paths must remain within the scenario directory.')
table(['Field','Meaning'],[
 ('name','Optional descriptive metadata; the file name controls the terminal label'),
 ('status','ready by default; draft and disabled prevent execution'),
 ('default_condition','The default key in conditions'),
 ('conditions','One or more complete operating-condition mappings'),
 ('solution','Steady initialization, hold, transient, and acceptance settings'),
 ('inputs','Inline time histories keyed by supported device input names'),
 ('events','Legacy power_ramp definitions; conflicting writers are rejected'),
 ('terminal.calibration_files','Optional calibration file or list of files offered for each condition')], [1.7,5.0])
p('Start a new case by copying an existing case that uses the required domain. Preserve the geometry and physics declarations '
  'unless the study requires a documented change. Keep reactor.thermal_power_W and circulator.mass_flow_kg_s at the intended initial values. '
  'Changing a future table value must not change these initial operating values.')
code('Copy-Item config/scenarios/power_table_linear.yaml `\n  config/scenarios/my_case.yaml')
p('The preceding command uses PowerShell continuation. Edit my_case.yaml in a text editor. '
  'Remove a legacy events block if replacing its core.power signal with an input table. The compiler rejects two writers for the same input.')
p('Saved pressure-loss calibration is valid only for its initial operating inputs and condition. '
  'A later transient table does not refit K. An actual change to the initial point or geometry may require recalibration.')

chapter('4 Inline Input Tables')
p('An input table defines an absolute command value as a function of simulation time. '
  'Use the exact target name and SI unit. The first point must occur at zero and match the initial steady operating input.')
code('inputs:\n  core.power:\n    unit: W\n    interpolation: linear\n    after_last: hold\n    data:\n      - [0,   350000000]\n      - [400, 350000000]\n      - [420, 280000000]\n      - [450, 280000000]\n      - [480, 310000000]\n      - [600, 175000000]')
table(['Field','Required','Accepted values'],[
 ('unit','Yes','W for core.power; kg/s for main_circulator.mass_flow'),
 ('data','Yes','At least two numeric [time_s, value] rows'),
 ('interpolation','No','linear default; previous; half_cosine'),
 ('after_last','No','hold only; this is the default')], [1.35,.7,4.65])
p('Times must strictly increase and values must be finite. Power must be nonnegative. Prescribed mass flow must remain positive. '
  'The last data time may not exceed the simulation end time. A final step change must occur before that end time so a response interval exists.')
p('A missing unit, unsupported target, duplicate time, initial mismatch, conflicting writer or unrecognized input field is an error. '
  'The current implementation uses no arbitrary expressions, embedded Python, or external CSV history loader.')

chapter('5 Interpolation and Timing')
table(['Method','Between two rows','At a data time'],[
 ('linear','Straight line from the earlier value to the later value','The listed value is reached'),
 ('previous','Hold the earlier value until the later time','Switch to the new listed value'),
 ('half_cosine','Smooth monotonic transition with zero endpoint slope','The listed value is reached')], [1.15,3.3,2.25])
p('All methods hold the final value after the last row. Equal consecutive values produce a hold. '
  'Linear or half-cosine profiles can represent repeated reductions and recoveries using one table. '
  'A dense table approximates an arbitrary nonlinear history; the accuracy of that representation depends on the table itself.')
p('For a step at 400 s, previous interpolation needs a row [0, 350000000] followed by [400, 280000000]. '
  'For a ramp starting at 400 s, linear interpolation needs [0, 350000000], [400, 350000000] and a later target row. '
  'These two definitions intentionally have different time behavior.')
p('The first actual change must occur after zero. Set solution.hold_transient.t_end_s to the earliest change time across all inputs. '
  'The solver integrates that initial period; it does not fill it with copied equilibrium values.')
p('Table Knots Adaptive Steps and Log Intervals', 'Heading 2')
p('Every post-hold table knot is an integration boundary. Adaptive solver steps lie inside those boundaries. '
  'CSV rows retain accepted solver times and are not a uniform sampling grid.')
p('Edit config/simulation.yaml before a run to set the progress interval. The positive integer every_steps counts '
  'accepted steps cumulatively across the hold and all transient segments. With 5, periodic rows appear at steps 5, 10, 15 and so on. '
  'Simulation time and wall time never trigger periodic rows. Start, completion and retry messages are separate status reports. '
  'The menu and command line do not provide interval overrides.')
code('# config/simulation.yaml\nprogress_logging:\n  every_steps: 5')
p('Each calculation reads this file once; edits apply to the next calculation. With --config-dir, the file is read from that directory. '
  'A missing file or invalid interval is an error. The effective interval, file path and SHA256 are recorded in result metadata. '
  'Logging does not change adaptive integration or CSV sampling.')
p('At an input discontinuity the preceding segment uses the left limit. The next segment consistently initializes '
  'the right-side algebraic variables and derivatives while keeping differential states continuous. '
  'The combined CSV contains one row at that time with the right-side state. Conservation quadrature uses the left limit '
  'for the preceding interval so the jump does not appear to occur early.')

chapter('6 Device Inputs and Model Restrictions')
table(['Target','Unit','Model interpretation'],[
 ('core.power','W','Total prescribed power deposited using the configured core distribution'),
 ('main_circulator.mass_flow','kg/s','Positive inlet flow command in the closed-loop prescribed-flow model')], [2.05,.55,4.1])
p('The core power command uses the existing specified-total-power provider. It is a prescribed thermal input, '
  'not a reactivity command or a feedback control law. Scram and decay-heat calculations require their own physical inputs and models.')
code('inputs:\n  main_circulator.mass_flow:\n    unit: kg/s\n    interpolation: linear\n    after_last: hold\n    data:\n      - [0,   157.1]\n      - [400, 157.1]\n      - [420, 141.39]\n      - [600, 141.39]')
p('The flow table directly constrains circulator inlet flow. Required pressure rise is calculated by the connected loop. '
  'The circulator heat law retains its initial rated flow reference during the transient; the changing command must not '
  'reset that reference at each segment.')
p('A physically predicted loss of flow requires a drive or torque model, rotor inertia, a supported performance map, '
  'and appropriate low-flow hydraulics. Setting a flow command to zero is not a pump-trip model and is rejected here. '
  'Speed, pressure-rise, drive-enabled and valve command targets are currently unsupported.')
p('Several supported targets may be placed in the same inputs mapping. Each has its own table and unit. '
  'The first change across all tables determines the initial hold boundary, and the union of their knots defines later integration boundaries.')

chapter('7 Solver Settings and Acceptance')
p('Use solution.method: steady_then_transient for changing inputs. The steady Newton and Jacobian settings '
  'remain those of the existing scenario. Use solution.hold_transient for the initial undisturbed interval and '
  'solution.transient for the changing-input calculation.')
code('solution:\n  method: steady_then_transient\n  # Retain the existing newton, jacobian and acceptance mappings.\n  hold_transient:\n    t_end_s: 400.0\n    dt_initial_s: 0.05\n    rtol: 1.0e-5\n    atol: 1.0e-5\n    max_step_s: 50.0\n    max_order: 5\n  transient:\n    t_end_s: 600.0\n    dt_initial_s: 0.05\n    rtol: 1.0e-5\n    atol: 1.0e-5\n    max_step_s: 5.0\n    max_order: 5\n    acceptance:\n      mass_error_rel_max: 1.0e-7\n      energy_error_rel_max: 1.0e-3')
p('This excerpt supplements the retained mappings and is not a complete input file. Appendix A contains a complete example. '
  'All listed time and tolerance values must be positive and finite. BDF order must be an integer from 1 to 5.')
p('Steady residual and hold drift checks assess initialization. Transient acceptance assesses the history after the first change, '
  'separately from the long initial hold. Conditions acceptance limits are upper bounds applied to maxima over saved history. '
  'A saved-history maximum is not proof that an unresolved continuous-time peak has been captured.')
p('Choose limits before comparison. For a new use case, refine time tolerances and maximum step and compare temperatures, '
  'pressures and conservation. Do not enlarge limits simply to obtain PASS. --no-hold is rejected for event scenarios.')

chapter('8 Example Scenarios and Editing Procedure')
table(['File','Input history'],[
 ('steady_state.yaml','Initial S0 examples with no changing command'),
 ('power_80_percent.yaml','Legacy half-cosine reduction from 350 to 280 MW over 400 to 420 s'),
 ('power_50_percent.yaml','Legacy half-cosine reduction from 350 to 175 MW over 400 to 460 s'),
 ('power_table_linear.yaml','Inline power table with reductions, a hold and a recovery'),
 ('power_table_step.yaml','Inline step commands at 400 and 500 s'),
 ('flow_table_linear.yaml','Inline prescribed flow reduction from 157.1 to 141.39 kg/s')], [2.15,4.55])
steps(['Copy the closest supplied YAML to a new filename within config/scenarios/.',
       'Retain the initial conditions for a study that is intended to share the rated initial state.',
       'Replace the inputs table, or replace a legacy events block with inputs. Keep one writer per target.',
       'Check zero-time values, units, increasing times and the final-value policy.',
       'Set the hold end to the earliest change and the transient end to the required observation time.',
       'Run a short acceptance exercise before committing to a long history. Then run the full-duration case.',
       'Review numerical checks, the input command trace and device outputs. Refine time settings when needed.'])
p('Legacy compatibility', 'Heading 2')
code('events:\n  - type: power_ramp\n    at_s: 400.0\n    duration_s: 20.0\n    target_fraction: 0.8')
p('Legacy ramps use a fraction of the initial power. They are normalized to the same signal mechanism. '
  'Use inputs to write an absolute table or combine independent power and flow commands. '
  'The existing geometry and property paths remain relative to the project root.')

chapter('9 Results and Plotting')
table(['File','Contents'],[
 ('*_states.csv','time_s and registry state values; 480 states in the current closed-loop transient'),
 ('*_outputs.csv','Device quantities plus command columns; 265 base outputs before added controls'),
 ('*_meta.json','Inputs, versions, units, initial and final summaries, extrema, events and checks'),
 ('execution.json','Terminal run command and completed failed or cancelled status'),
 ('run.log','Terminal calculation output written during execution'),
 ('figures/','Plots generated while browsing a result')], [1.55,5.15])
p('Changing-input results add control.Q_core_W and control.power_fraction. A flow signal also adds control.m_dot_kg_s. '
  'The metadata includes normalized input tables and segment statistics. Review the commanded history before interpreting the response.')
code('python -m hamster.results <outputs.csv> --list --filter T_he\n\npython -m hamster.results <outputs.csv> --variables \\\n  control.Q_core_W core.solid.T_fuel_max \\\n  --save output/figures/my_history.png --celsius')
p('Replace angle-bracket placeholders with actual paths. These multiline commands use shell-specific continuation; '
  'they can always be entered as a single line. Quote exact array column names when the shell treats brackets specially.')
p('Graphs use actual saved times, group recognized units on separate axes and mark input changes. --delta plots '
  'change from the initial value. --celsius converts temperature axes from K to degrees Celsius. '
  'PNG SVG and PDF are supported. --show opens a Matplotlib window.')
p('fuel_temperature_max_K and core.solid.T_fuel_max refer to a compact-center temperature estimate, not a TRISO kernel maximum. '
  'Model helium inventory used for conservation is distinct from the estimate that includes static stagnant volumes. '
  'An observation at the final time need not be a new equilibrium.')

chapter('10 Diagnostics and Troubleshooting')
table(['Diagnostic','Action'],[
 ('Unsupported target or unit','Use core.power with W or main_circulator.mass_flow with kg/s in its supported model.'),
 ('First value must match initial input','Correct the zero-time command or explicitly change and revalidate the initial operating point.'),
 ('Times must strictly increase','Remove duplicate times. Use previous interpolation to represent a jump.'),
 ('Hold end must equal first change','Set hold_transient.t_end_s to the earliest actual change across all tables.'),
 ('Conflicting writers','Remove core.power from inputs or remove its legacy events block.'),
 ('Calibration fingerprint mismatch','Restore the initial inputs or generate and review a new calibration.'),
 ('Inconsistent initialization','Check initial values and model constraints. Inspect the residual and preserve the failure log.'),
 ('Numerical acceptance FAIL','Inspect conservation and time resolution before changing model assumptions or limits.')], [2.05,4.65])
p('Command-line exit codes are 0 for checks performed and passed, 2 for invalid or unsupported input, '
  'and 3 for a numerical solve or verdict failure. The terminal remains open after a failed child run; '
  'inspect execution.json and run.log to determine its status.')
p('Ctrl+C terminates the running calculation and records cancellation. An incomplete run does not have the same status '
  'as a completed result. Existing output files are not evidence that a different failed run passed.')
p('If the banner is monochrome, the dedicated launcher clears the inherited NO_COLOR flag. '
  'Redirected output intentionally uses an ASCII fallback. Restart the terminal after changing Python source files; '
  'returning to the scenario list is sufficient after changing YAML files.')

chapter('11 Execution Structure and Verification')
table(['Existing module','Responsibility'],[
 ('system/scenarios.py','Discover files and check basic catalog eligibility'),
 ('system/events.py','Validate and evaluate signals; normalize legacy ramps; identify boundaries'),
 ('system/builder.py','Attach supported input signals to device models'),
 ('system/simulation.py','Initialize, integrate, restart at boundaries, combine histories and assess results'),
 ('solvers/dassl.py','Adaptive BDF solution and consistent initialization'),
 ('validation/conservation.py','Mass and energy diagnostics with explicit jump-side quadrature')], [2.15,4.55])
p('No new operational module is required for each scenario. The table evaluator is a pure function of time and '
  'the immutable input definition. Residual evaluation does not advance event state or change controller memory. '
  'New device inputs require an explicit model binding and capability check.')
p('Automated tests cover table endpoints, interpolation, malformed values, initial mismatches, writer conflicts, '
  'boundary continuity and right-side step records. Short real-model cases exercise power steps and prescribed-flow changes. '
  'Existing solver and scenario regressions check compatibility. The independent constant-step quadrature test checks '
  'that a discontinuity is not integrated backward into the preceding interval.')
code('python -m pytest -q\npython -m pytest -q tests/integration/test_events.py')
p('For a production study, retain the exact scenario, geometry, operation and property files; calibration basis; '
  'code revision and working-copy status; solver settings; execution log; and all result files. '
  'The manual build records source hashes in manual_manifest.json so this edition can be compared with later source changes.')
p('Regression tests and conservation checks verify implementation behavior within their stated scope. '
  'They do not replace independent model validation, time and spatial convergence studies, or assessment of experimental uncertainty.')

chapter('12 References')
p('Document organization references', 'Heading 2')
p('The report-style cover, document identifier and revision, contents, numbered technical sections, input descriptions, '
  'worked procedures and troubleshooting organization draw on the public documents below. '
  'HAMSTER uses its own project identity, input language and implementation; institutional logos, approval signatures, '
  'government contract statements and endorsement language have not been reproduced.')
p('[1] G. L. Mesina. RELAP5-3D Developer Guidelines and Programming Practices. INL/EXT-13-29228, May 2013. '
  'Idaho National Laboratory. Used for report identity, contents and technical section organization. '
  'https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/5712470.pdf')
p('[2] R. C. Ward and colleagues. User Guide for REFoffSpec Version 1.5.4. ORNL/TM-2011/403, September 2011. '
  'Oak Ridge National Laboratory. Used for user-guide organization, operating procedures and reference sections. '
  'https://info.ornl.gov/sites/publications/files/Pub32808.pdf')
p('[3] W. A. Wieselquist and R. A. Lefebvre, editors. SCALE 6.3.1 User Manual. ORNL/TM-SCALE-6.3.1, 2023. '
  'The online introduction illustrates numbered sections, input examples and capability tables. '
  'https://scale-manual.ornl.gov/6.3.1/Introduction.html')
p('Project implementation references', 'Heading 2')
p('The authoritative input behavior is implemented in system/events.py, system/builder.py and system/simulation.py. '
  'Additional project references are README.md, docs/config_schema.md and docs/model.md. '
  'The complete executable cases are in config/scenarios/.')
p('All external references were consulted on November 29 2026. They are formatting and organization references for '
  'this manual, not validation sources for the HAMSTER input language or its numerical results.')

lines = EXAMPLE.read_text(encoding='utf-8').splitlines()
for i in range(0, len(lines), 34):
    chapter('Appendix A Complete Input Example' if i == 0 else 'Appendix A Complete Input Example Continued')
    if i == 0:
        p('Save the following pages as one YAML file under config/scenarios/. This complete input uses the physical '
          'settings of power_table_linear. Descriptive comparison and output lists are omitted; registry outputs are still saved.')
    else:
        p('Continue the same YAML file. Preserve indentation; do not insert a second YAML document separator.')
    code('\n'.join(lines[i:i+34]))

OUT.mkdir(parents=True, exist_ok=True)
dest = OUT / 'HAMSTER_Scenario_Input_and_Execution_Manual.docx'
doc.save(dest)
paths = [ROOT / 'main.py', ROOT / 'requirements.txt', ROOT / 'config/simulation.yaml', EXAMPLE, Path(__file__)]
for folder in ('system', 'solvers', 'hamster', 'config/scenarios'):
    paths += [p for p in (ROOT / folder).rglob('*') if p.suffix in {'.py', '.yaml', '.yml'}]
manifest = {'document': str(dest), 'document_id': 'HAMSTER UM 2026 01', 'revision': 2,
            'issue_date': '2026-11-29', 'sources_sha256': {
                p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(paths))}}
(OUT / 'manual_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
print(dest)
