input:
  file: "ppCF_results_Source.root"

plot:
  canvas_name: "Source Comparison"
  width: 800
  height: 800

pads:
  top:
    y_min: 0.0
    y_max: 0.6
    logy: false
  bottom:
    y_min: -120.0
    y_max: 60
    logy: false

axes:
  x_title: "r (fm)"
  y_title_top: "4#pir^2 S(r) (fm^{-1})"
  y_title_bottom: "V(r) (MeV)"

sources:
  - name: "hSource_R1.249"
    label: "pp, r_{0} = 1.249 fm"
    color: 861
    linestyle: 1
    linewidth: 2

  - name: "hSource_R4.200"
    label: "PbPb 30-50 %, r_{0} = 4.200 fm"
    color: 807
    linestyle: 1
    linewidth: 2

  - name: "hSource_R5.460"
    label: "PbPb 10-30 %, r_{0} = 5.460 fm"
    color: 814
    linestyle: 1
    linewidth: 2

  - name: "hSource_R6.730"
    label: "PbPb 0-10 %, r_{0} = 6.730 fm"
    color: 1
    linestyle: 1
    linewidth: 2

potential:
  name: "hPotential_R1.249"
  label: "Argonne #nu18 potential"
  color: 881
  linestyle: 7
  linewidth: 2

legend:
  x1: 0.6
  y1: 0.6
  x2: 0.88
  y2: 0.88