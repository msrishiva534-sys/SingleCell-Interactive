# Teaching copy only. Reading these notes never submits an analysis input.
# Each step has a question, reason, working assumption and a way to challenge it.
pl_step_notes <- list(
  import = c(
    "What does one number count?",
    "The same integer could count sequencing reads or distinct molecules. The answer determines which comparisons make sense.",
    "Each row identifies one measured feature and each column represents the barcode you intend to study.",
    "Verify the units, any earlier correction and how cells were called. A raw droplet file can include empty droplets."),
  qc = c(
    "Which cells should enter the comparison?",
    "We inspect the original totals before scaling because scaling can erase a warning sign such as unusually few counts.",
    "Most cells in the same capture provide a useful reference for spotting unusual measurements.",
    "Check whether one sample or population loses many cells. A healthy group can naturally have less RNA. Review its genes before excluding it."),
  trace = c(
    "Where did this value come from?",
    "Trace one gene in one cell from the recorded count to its share of the cell’s total. For example, 2 of 100 counts is a larger share than 3 of 300.",
    "The gene ID and the total across the cell’s measured genes are the right references for this comparison.",
    "Check the exact gene ID and both cell totals. A zero means no count was recorded. The gene could still be expressed."),
  artifacts = c(
    "Could the signal come from another cell?",
    "Free RNA can add stray counts. Two cells in one droplet can make one barcode look like a mixture. These explanations call for different checks.",
    "The background sample reflects this capture, or the simulated mixtures resemble real doublets.",
    "Compare the original marker pattern with the preview. A real transition can also show markers of two populations. Review it before adopting a change."),
  normalize = c(
    "Which difference do you want to keep?",
    "More counts can mean better capture or a cell with more RNA. Dividing by the cell total compares gene shares across cells measured at different depths.",
    "The mix of genes is what matters for your question. A change in total RNA could also be biologically important.",
    "Imagine doubling every count in a cell. A gene with 1 of 100 counts now has 2 of 200. Both are 1%, so Log 1,000 gives the same value. To detect a change in total RNA, look for an independent measurement."),
  terrain = c(
    "Why group cells and genes?",
    "A count matrix can contain millions of entries. Sorting by raw totals puts genes with similar totals together and does the same for cells. Averaging each block lets you compare the same entries across methods.",
    "The average captures the pattern you care about. A few high counts can hide many zeros, and sorting alone can create a peak.",
    "Open How the matrix is split. Inspect zeros and ones, then try file order. A smooth peak alone cannot show that a method preserved your biology."),
  models = c(
    "How surprising is this count?",
    "A cell with more measured RNA has more chances to record a gene. A simple model gives us a count to expect at that cell’s total.",
    "A common gene share gives a useful starting point for comparing cells with different totals. The assumed spread determines how unusual a difference looks.",
    "Compare cells with similar totals. If one cell type consistently differs, a shared expectation may hide a real pattern."),
  features = c(
    "Which genes should shape cell similarity?",
    "Using every noisy measurement can obscure a signal. The default ranking favors genes whose counts depart from a constant share across cells.",
    "The highest scores include the biological differences you care about. Technical effects can also rank highly.",
    "Find your marker near the cutoff and compare grouping with and without it. Screening cells changes who is studied. Selecting genes changes what describes them."),
  two = c(
    "What does one component leave out?",
    "With just two genes you can see how a line captures variation and what disappears when each point is projected onto it.",
    "The two chosen genes illustrate a pattern worth examining. This lesson uses the log reference calculated with all genes in each cell’s total.",
    "Try scaling on and off. A gene with a wider spread can dominate the line. The active full PCA may use different expression values."),
  pca = c(
    "Which patterns vary together?",
    "Principal component analysis (PCA) combines selected genes into fewer coordinates. Those coordinates let you compare cells across many genes at once.",
    "Large differences in the chosen genes capture useful biology. Depth, batch and scaling can also drive a component.",
    "Inspect the genes driving a component and the cells at each end. See whether keeping fewer components removes a pattern you care about."),
  neighbors = c(
    "Which cells have similar expression?",
    "The graph connects each cell to nearby cells in the chosen components. Later maps and clusters use these connections.",
    "The distance, components and neighborhood size reflect the kind of similarity you care about.",
    "Change one setting at a time and check which neighbors persist. A large neighborhood can pull a small population into a larger one."),
  umap = c(
    "Can you see the neighborhoods?",
    "UMAP draws a low-dimensional view of the graph so you can inspect local relationships that are hard to see in many dimensions.",
    "The map keeps enough of each cell’s original neighbors nearby to make a local pattern useful.",
    "Check neighbor overlap and try another seed. Count the cells directly. Island area and gaps can change when the graph stays fixed."),
  batches = c(
    "Could processing separate similar cells?",
    "Harmony adjusts a copy of the cell coordinates so you can compare neighbors before and after accounting for batch.",
    "Comparable populations occur across batches. If every treatment was processed in its own batch, the two effects cannot be separated from these data alone.",
    "Compare treatment and cell type across batches first. After adjustment, check both batch mixing and whether known marker differences survive."),
  clusters = c(
    "Which groups have many connections?",
    "Leiden looks for cells linked more strongly within a group. It uses the graph, so you can test a proposed group independently of the map layout.",
    "A densely connected group may reflect a shared biological state. The graph settings can also create boundaries along a continuous change.",
    "Try another resolution or seed and inspect the same cells. Withhold a defining gene to see whether other genes still support the group."),
  typing = c(
    "What identity fits these cells?",
    "Comparing expression with reference cells gives you candidate names to check against marker genes.",
    "The reference contains the relevant cell types, comes from a compatible species and shares enough measured genes with your sample.",
    "Inspect conflicting markers and uncertain assignments. Two methods can agree because both lack the same cell type."),
  de = c(
    "Who provides an independent measurement?",
    "Comparing cells can highlight markers. To compare conditions, sum original counts within each sample and cell type so donors can be compared.",
    "The donors provide independent evidence and the cells represent comparable populations. Paired measurements from one donor belong together.",
    "Check sample labels, pairing and the direction of change in each donor. Many cells from one donor still represent one donor."),
  export = c(
    "What changed when you changed a setting?",
    "Lock a reference run so you can compare the same cells, genes and connections and record how the result was made.",
    "Changing one decision at a time helps isolate its effect. A stable result can still reflect a shared bias.",
    "Check which cells are shared and which settings differ. Inspect what the export includes before sharing identifiers or review notes."),
  class_matrix = c(
    "Why start with one square?",
    "A bag stands for one cell and a color stands for one gene. A square tells you how many pencils of one color were counted in that bag.",
    "In this example each pencil represents one counted molecule. Several sequencing reads can come from the same molecule.",
    "Compare Bob and Joe. Count their red pencils, then count all their pencils. Which question needs the total?"),
  class_qc = c(
    "Which bags look unusual?",
    "Compare the original totals, variety of colors and dominant colors before resizing any bag. Resizing would hide differences in totals.",
    "The other bags give a useful reference for spotting outliers. A small classroom can give an unstable reference.",
    "Change a cutoff and follow the same bag. Inspect its contents before deciding whether it should leave the comparison."),
  class_artifacts = c(
    "What could explain a mixed bag?",
    "Stray pencils and two bags poured together can both produce an unexpected color. The classroom lets you inspect the two mechanisms separately.",
    "The chosen background mix and the simulated pair are plausible examples. They illustrate possibilities for the observed counts.",
    "Change how many orange pencils you believe belong to Amy. Then compare a known two-bag mixture with the original bags."),
  class_review = c(
    "Who stays in the class?",
    "A flag invites a decision about one bag. Keeping or excluding it changes which bags contribute to the next calculation.",
    "The recorded decisions reflect what you know about each bag. Unusual contents alone do not establish damage.",
    "Follow one flag to the evidence behind it. Check the retained list before interpreting an average or choosing a median target."),
  class_expression = c(
    "Why can different counts give the same value?",
    "Giving each bag a common total lets you compare the fraction of each color. The log step reduces the influence of very large values.",
    "Color proportions answer the question. A difference in the total number of pencils may itself be important.",
    "Compare Bob and Joe before and after scaling. Change the target and check which part of the calculation stays the same."),
  class_export = c(
    "Which choice changed the answer?",
    "Save a reference, change one decision and compare the results. That makes the effect of the decision easier to follow.",
    "The runs differ in the decision you meant to test. A changed list of retained bags can affect several values together.",
    "Check who stayed in both runs. Trace a changed value back to the bag’s counts, its total and the target."),
  triangle = c(
    "How much can a single direction capture?",
    "Project the red and green measurements onto one line. The distance from the point to that line shows how much the projection misses.",
    "Variation along the line is the part you want to preserve. The fixed classroom uses all 25 colors when finding each bag’s total.",
    "Follow BagX from its original point to the line. Add the second direction and inspect the difference."),
  rulers = c(
    "How many directions do you need?",
    "Keeping fewer components makes comparisons simpler. It can also change which bag lies closest to BagX.",
    "The directions with the most overall variation preserve the relationships you care about for a particular bag.",
    "Keep the same colors and vary the number of components. Then change the colors. That fits a new PCA, so it changes the directions too.")
)

# Use a local tab pair above the real controls. Existing Shiny tabs, fits and
# input bindings stay mounted and visible while a reader changes the explanation.
pl_step_motivation <- function(ns, key) {
  x <- pl_step_notes[[key]]
  stopifnot(length(x) == 4L)
  id <- ns(paste0("why_",key))
  tab <- function(part, title, selected) {
    shiny::tags$button(type="button", role="tab", id=paste0(id,"_",part),
      "aria-controls"=paste0(id,"_",part,"_panel"),
      "aria-selected"=if (selected) "true" else "false",
      tabindex=if (selected) "0" else "-1", title)
  }
  shiny::tags$section(id=id, class="pl-why", "data-step"=key,
    shiny::div(role="tablist", "aria-label"=x[1],
      tab("purpose","Why this step?",TRUE), tab("check","Assumptions & checks",FALSE)),
    shiny::div(role="tabpanel", tabindex="0", id=paste0(id,"_purpose_panel"),
      "aria-labelledby"=paste0(id,"_purpose"),
      shiny::p(shiny::strong(x[1]), " ", x[2])),
    shiny::div(role="tabpanel", tabindex="0", id=paste0(id,"_check_panel"), hidden=NA,
      "aria-labelledby"=paste0(id,"_check"),
      shiny::p(shiny::strong("Assumption"), " ", x[3]),
      shiny::p(shiny::strong("What to check"), " ", x[4])))
}
