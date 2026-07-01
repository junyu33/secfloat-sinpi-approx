# Course Submission Package

This project targets the course report:

```text
面向安全浮点计算的初等函数近似方法比较：以 SecFloat 中的 sinpi 计算为例
```

## Files to Submit

Prepare these final deliverables before submission:

1. Paper in Word and/or PDF format.
2. Plagiarism-check report.
3. AI-detection report.

The paper should include a source-code link. If the code is submitted as a repository, link to the root project repository and mention the EzPC fork requirement below.

## Report Requirements

Use this checklist when finalizing the paper:

- At least 4 pages.
- At least 5000 words.
- At least 20 references.
- Chinese text should be no more than half of the paper.
- Run an actual experiment, not only a survey.
- Include data preprocessing: input domain, sampling, range reduction, and reference values.
- Compare at least three approximation methods.
- Include ablation experiments, preferably degree and segment ablations.
- Include the main metrics: max absolute error, plaintext runtime, and secure-computation proxy cost.

## Repository Contents

- `scripts/`: experiment, plotting, and EzPC source-inspection scripts.
- `results/`: generated tables and figures used by the report.
- `notes/`: working notes for experiment design, source mapping, and report outline.
- `skills/`: repo-local Codex skills for metric and report-writing conventions.
- `third_party/EzPC/`: local EzPC fork/clone used for source inspection and SCI build experiments.

## EzPC Fork Reproducibility Note

The current local EzPC work depends on a SEAL submodule fix:

```text
SEAL commit: dba2b899 Include mutex for shared lock guard
EzPC commit: 7f66b13 Track reproducible SCI build fixes
```

For another machine to reproduce the EzPC build, the SEAL commit must first be pushed to an accessible SEAL fork or remote. Then the EzPC parent commit that points to that SEAL submodule commit must be pushed to an accessible EzPC fork. If only the EzPC parent commit is shared while the SEAL commit remains local, `git submodule update` will not be able to fetch the referenced SEAL commit.

Until those remotes exist, keep `third_party/EzPC/` as a local working clone rather than committing it into the course-project root repository.
