# HOWTO — how this app is built, and why

A running explanation of every decision in this project, written for someone who
knows research computing well and web development not at all.

The other documents in `docs/` record _what_ was decided. This one explains
_why_, and assumes none of the vocabulary. Where a web concept has a decent
analogue in MATLAB, Python or numpy, the analogy is given — not because they are
identical, but because it is easier to learn a new thing as "X, but with these
differences" than from a blank page.

Each decision is written in the same shape:

> **What it is** — the concept, from scratch.
> **Why we chose it** — the reason it earned its place here.
> **What we didn't choose** — the alternative, and what it would have cost.

Sections are added as milestones land. Nothing is written in advance.

---

## Contents

- [Part 0 — What are we actually building?](#part-0--what-are-we-actually-building)
- [Part 1 — Deciding what's true before writing code (M0–M1)](#part-1--deciding-whats-true-before-writing-code-m0m1)
- [Part 2 — The toolchain (M2)](#part-2--the-toolchain-m2)
- [Part 3 — The language and how strictly we run it](#part-3--the-language-and-how-strictly-we-run-it)
- [Part 4 — Testing](#part-4--testing)
- [Part 5 — Shipping it: CI and deployment](#part-5--shipping-it-ci-and-deployment)
- [Part 6 — Git decisions](#part-6--git-decisions)
- [Part 7 — The parser (M3)](#part-7--the-parser-m3)
- [Part 8 — Resampling (M4)](#part-8--resampling-m4)
- [Part 9 — The body model (M5)](#part-9--the-body-model-m5)
- [Part 10 — Finding the bottom bracket (M6)](#part-10--finding-the-bottom-bracket-m6)
- [Glossary](#glossary)

---

## Part 0 — What are we actually building?

### The one-sentence version

A web page that does everything `vantage_com.m` did, running entirely inside the
visitor's browser, hosted for free as static files.

### The mental model that matters most

There are two broad ways to build a web application, and the difference governs
almost every decision below.

**Server-side.** The visitor uploads their `.pose` file to a computer you rent.
That computer runs the analysis and sends back a picture. This is the shape most
people picture when they hear "web app". It means you have a machine to pay for,
patch and monitor; you are now storing other people's data, which brings real
obligations; and if the machine is down, the app is down.

**Client-side.** You send the visitor the _program itself_ — the analysis code,
compiled to JavaScript — and their own browser runs it on their own file. The
file never leaves their laptop. There is no server doing work, so there is
nothing to rent, nothing to patch, and no data to be responsible for.

We are building the second kind. Think of it as shipping someone a copy of your
MATLAB function rather than asking them to email you their data.

This is why the landing page says "your capture is never uploaded" — it is not
marketing, it is a structural fact about how the thing is built, and it happens
to be the single best answer to "why should a bike fitter trust this?"

### What "static hosting" means

GitHub Pages will serve files, and only serve files. Give it an `index.html` and
some JavaScript, and it hands them to anyone who asks. It will not run code for
you. That constraint is _free hosting forever_, and everything in Part 5 exists
to work within it.

### What actually gets sent to the browser

Three things: an HTML file (the page skeleton), a CSS file (how it looks), and a
JavaScript file (everything it does). The last one currently weighs 227 kB, or
73 kB compressed — about the size of a JPEG. You will see me care about that
number, because every kilobyte is something a visitor on a phone waits for.

The job of the "toolchain" in Part 2 is to take a few dozen source files written
for humans and produce those three files.

---

## Part 1 — Deciding what's true before writing code (M0–M1)

Before any web work, there was a problem: we had two existing implementations of
the model — the MATLAB original and a partial Python notebook — and they
disagreed with each other by about 14 mm.

You cannot port code you do not trust. So M0 and M1 were spent establishing what
the correct answer actually is. This is documented in full in
[`docs/M0-reconciliation.md`](docs/M0-reconciliation.md); the part worth
repeating here is the _method_, because it shaped everything after.

### Decision: build a reference implementation, not a port

**What it is.** `code/reference/vantage_com_ref.py` is a third implementation of
the model. It is not the thing we ship. Its only job is to be _correct_, and to
be the answer key the TypeScript version is graded against.

**Why we chose it.** Both existing versions turned out to have defects — the
MATLAB one had a typo that made the trunk about 20% too short, the Python one
double-counted shoe mass and used a two-quadrant arctangent where it needed four
quadrants. Porting either would have baked in a bug. Writing a corrected third
version, then proving it can _reproduce the MATLAB output exactly_ when its
corrections are switched off, separates "we changed the answer on purpose" from
"we broke something in translation".

**What we didn't choose.** Translating `vantage_com.m` line by line and comparing
against its published results. That would have looked faster and would have
silently inherited every defect, and we would have had no way to tell the two
kinds of difference apart.

**The transferable lesson.** When replacing a system, the hard part is almost
never the new code. It is establishing a trustworthy definition of "correct"
before you start. In a research context this is second nature; it is
under-practised in software, and being visibly good at it is a genuine edge.

### Decision: golden fixtures as the contract

**What it is.** A _fixture_ is saved test data. `code/reference/export_fixtures.py`
runs the Python reference over three real captures and writes every intermediate
result to JSON — parsed markers, resampled markers, the segment positions, the
centre of mass, the final number. The TypeScript port is then tested against
those files.

The Python equivalent you may know is a regression test with a saved `.npz`; the
term "golden file" is the common web/systems name for the same idea.

**Why we chose it.** The port can now be built one stage at a time, with each
stage independently verified. When something is wrong, the failing fixture tells
you _which stage_, which is the difference between an afternoon and a week.

**One design detail worth stealing.** Each fixture stores two kinds of check:
every tenth frame in full, _and_ mean/min/max computed over the **complete**
series. Without the second kind, a port with a bug affecting only the frames
between the samples would pass. Sampled checks are cheap to store; summary
statistics are what stop them being gameable.

---

## Part 2 — The toolchain (M2)

This is the part with the most unfamiliar vocabulary and the least conceptual
difficulty. Nearly every tool here exists to solve a problem that MATLAB solves
by having one vendor ship everything in the box.

### `package.json` — the project manifest

**What it is.** A single file listing what the project is called, what it depends
on, and what commands it can run. The closest analogues you know are
`requirements.txt`, `environment.yml`, or a `pyproject.toml`.

Two lists of dependencies, and the distinction matters:

- **`dependencies`** — code that becomes part of what you ship to the visitor.
  React is here, because the app needs React to run in the browser.
- **`devDependencies`** — tools used to build and check the project, which never
  reach the visitor. The test runner, the type checker, the linter.

Keeping them separate is what stops your test framework being downloaded by
every person who visits the site.

**The `scripts` block** is a set of named commands, so `npm run typecheck` runs
whatever that name is bound to. It means anyone — including the CI server —
can run the project's checks without knowing the underlying invocations.

### `package-lock.json` and `node_modules`

**What they are.** `package.json` says "React 19.2.8 _or any compatible later
version_" (that's what the `^` means). That's deliberately loose, so you can
pick up bug fixes. But loose means two people can install different versions and
get different behaviour.

`package-lock.json` is the resolution of that looseness: the exact version of
every package, including the dependencies of your dependencies, that was actually
installed. It's generated, it's committed to git, and you don't edit it by hand.
It is the reason `npm ci` on the CI server installs bit-for-bit what's on your
laptop.

`node_modules/` is the folder those packages are unpacked into. It is large,
entirely reproducible from the lockfile, and never committed — the same
reasoning as not committing a conda environment.

### Vite — the build tool

**What it is.** Two things wearing one coat.

1. **A development server.** You run `npm run dev`, it serves the app locally,
   and when you save a file the browser updates in a fraction of a second
   without losing what you were doing. The tight edit-see loop is most of why
   frontend development feels productive.

2. **A bundler.** Browsers want a small number of files. You want to write many
   small ones. The bundler traces every `import` from a single entry point,
   works out what is actually reachable, and produces those three output files.
   Code you imported but never used gets dropped ("tree shaking"). The rough
   analogue is a compiler and linker, with dead-code elimination.

**Why we chose it.** It is the current default for this kind of project, it needs
almost no configuration, and its dev server is genuinely fast. Our entire
`vite.config.ts` is nineteen lines.

**What we didn't choose.** Webpack — older, far more configurable, and the
configurability is the problem; a Webpack setup is a small project of its own.
Or no bundler at all, shipping raw files, which works but means the browser
makes one request per source file.

**The one line that matters here:**

```ts
base: '/vantage-com/',
```

The site will live at `ross-wilkinson.github.io/vantage-com/`, not at the root of
a domain. Without this, the generated HTML asks for `/assets/index.js`, the
browser looks for it at `ross-wilkinson.github.io/assets/index.js`, and gets
nothing. This is the single most common way a first GitHub Pages deployment
fails, and it fails as a completely blank page with an error only visible in the
browser's developer console.

### React — the UI library

**What it is.** The problem React solves: a page showing live data has to be kept
in sync with that data, and doing that by hand ("when the frame counter changes,
find the knee angle label and update its text, and the chart cursor, and…") is
where UI bugs come from.

React inverts it. You write a function that takes the current state and returns a
description of what the page should look like _for that state_. When the state
changes, React re-runs your function and works out the minimal set of real
changes needed to get the page from what it was to what you described.

For an animation loop this is exactly the right model: you write "the rider looks
like _this_ at frame `n`" once, and playback is just `n` increasing.

**JSX**, the HTML-looking syntax inside the JavaScript, is a shorthand for
building that description. It is not HTML and it is not a template language; it
compiles to plain function calls.

**Why we chose it.** Overwhelmingly the most common choice, which matters for a
portfolio piece — it is what job descriptions ask for and what an interviewer can
read fluently. Its model also happens to fit data-driven visualisation well.

**What we didn't choose.** Svelte and Vue are both arguably nicer to write. Plain
JavaScript with no library would be entirely viable at this size. React wins here
on the strength of the ecosystem and on being the thing you want on the CV.

### Tailwind — styling

**What it is.** CSS is the language that controls appearance. The traditional
approach is to name a chunk of the page and describe it elsewhere:

```css
.rider-panel {
  display: flex;
  padding: 1.5rem;
}
```

Tailwind instead gives you tiny single-purpose classes you compose at the point
of use:

```tsx
<main className="mx-auto flex max-w-3xl flex-col px-6 py-16">
```

**Why we chose it.** Two reasons that only show up on a real project. You stop
inventing names for things that don't need names — naming is a genuine tax, and
`.rider-panel-inner-wrapper` is a real thing people end up writing. And you can
see exactly what an element looks like without opening another file, which
matters when styles interact across a large stylesheet.

**What we didn't choose.** Plain CSS, or CSS Modules (scoped stylesheets). Both
are perfectly good. The honest reason is that Tailwind is the current default in
the ecosystem this project is aimed at.

**Where it's configured:** `src/index.css` defines design tokens — the colour
palette, in one place:

```css
@theme {
  --color-side-left: ...;
  --color-side-right: ...;
}
```

Two of those exist for a domain reason. One body side is measured, the other is
synthesised, and they must be distinguishable at a glance — including by someone
who is colourblind, hence a colour pair chosen from a colourblind-safe scheme.
They are also deliberately unlike the interactive accent colour, so "this is
clickable" and "this is the right leg" never read as the same signal.

**Light mode is the default**, with dark mode as the variant. Backwards from
current fashion, chosen because this gets used on a laptop next to a trainer
under bright studio lighting.

---

## Part 3 — The language and how strictly we run it

### TypeScript

**What it is.** Browsers run JavaScript, which has no type declarations at all: a
variable holding a number can hold a string on the next line, and you find out at
runtime. TypeScript is JavaScript plus a type system. You write:

```ts
function parseNumber(raw: string, what: string): number;
```

and a checker verifies every call site before the code ever runs. The types are
then _erased_ — the JavaScript the browser gets has no trace of them. They exist
only to catch mistakes.

The nearest thing you have met is Python type hints, with one crucial difference:
Python's are advisory unless you run `mypy`, whereas here the check is part of
the build and a type error stops the build.

**Why we chose it.** On numerical code this earns its keep immediately. Marker
data flows through a dozen transformations; getting `[time, x, y, z]` confused
with `[x, y, z]` is a genuinely easy mistake and produces plausible wrong
numbers rather than a crash. The compiler catches that class of error for free.

### The strictness settings, and why they're on

In `tsconfig.app.json`:

```jsonc
"strict": true,
"noUncheckedIndexedAccess": true,
"noUnusedLocals": true,
"noUnusedParameters": true,
"erasableSyntaxOnly": true,
```

`strict` is a bundle of the sensible checks, including "this value might be
null — did you handle that?"

**`noUncheckedIndexedAccess` is the interesting one.** By default TypeScript
believes `array[5]` is a number. It isn't necessarily — the array might have four
elements, and JavaScript returns `undefined` rather than raising, so the mistake
propagates silently as `NaN`. With this flag on, `array[5]` has type
`number | undefined` and you are forced to acknowledge the possibility.

It is genuinely irritating. It is also exactly the failure mode of index-heavy
numerical code, which is what this whole project is, so it stays on. You'll see
`?? 0` and `?? ''` scattered through the parser — that's this flag being paid.

`erasableSyntaxOnly` bans the handful of TypeScript features that generate real
runtime code rather than vanishing. It keeps the "types are erased and cost
nothing" claim strictly true.

### ESLint and Prettier

Two tools that sound the same and are not.

**Prettier is a formatter.** It decides where the line breaks go. It has almost
no options, on purpose. The value is that formatting stops being a decision or a
review comment, and diffs only ever contain real changes.

**ESLint is a linter.** It looks for likely mistakes — an unused variable, an
`await` you forgot, an image without alt text. Think of it as MATLAB's Code
Analyzer warnings, but configurable and enforced.

They overlap slightly on stylistic rules, so `eslint-config-prettier` switches
off every ESLint rule that Prettier already handles. That's the last line of
`eslint.config.js` and the order matters — it has to come last to win.

---

## Part 4 — Testing

### Vitest

**What it is.** The test runner. `pytest`, essentially: it finds files named
`*.test.ts`, runs them, and reports.

```ts
it('rejects text that is not XML', () => {
  expect(() => parsePose('this is not a pose file')).toThrow(PoseParseError);
});
```

`describe` groups; `it` is one test; `expect(...)` makes an assertion. The test
name is a sentence that should read as a claim about the system, because that's
what shows up when it fails.

**Why we chose it.** It reuses the Vite configuration, so the tests and the app
are built the same way. Jest is the older, more common alternative and needs its
own parallel configuration to understand the same source files.

### jsdom

**What it is.** Tests run in Node, not in a browser — but our code calls
`DOMParser`, which is a browser feature. jsdom is an implementation of the
browser's document model in pure JavaScript, so browser-shaped code can be
tested without launching a browser.

`environment: 'jsdom'` in `vite.config.ts` is what turns it on.

**The limitation to know about.** jsdom implements structure but not _layout_: it
never computes that an element is 640 pixels wide, because nothing is being
drawn. Charting libraries measure their container and refuse to render at zero
width, which is why `src/test/setupTests.ts` fakes element dimensions. That file
looks like a pile of hacks; it is really one hack with a good reason.

### What we test, and what we deliberately don't

Tests aimed at _behaviour_, not at implementation. `App.test.tsx` asserts that
the page tells the visitor their file is never uploaded — the privacy promise —
rather than asserting that a particular component was rendered. The first breaks
only if the promise disappears; the second breaks every time you rename
something.

For the model code, the fixtures do the work: real captures in, known-correct
numbers out, with the tolerance stated and justified.

---

## Part 5 — Shipping it: CI and deployment

### GitHub Actions

**What it is.** A YAML file in `.github/workflows/` describing commands to run on
a fresh machine every time you push. Ours is `deploy.yml`.

The point is not automation for its own sake. It is that the checks run somewhere
that is _not your laptop_, so "works on my machine" stops being possible. A
dependency you installed and forgot to record fails immediately.

Our pipeline is deliberately ordered cheapest-first:

```
lint → typecheck → test → build
```

No sense spending forty seconds on a build to discover an unused import.

### The second job, and why it exists

```yaml
pii:
  - run: python tools/audit_pii.py
```

This repository contains real motion capture of real people. Two riders'
first names had to be replaced with pseudonyms before it could be public.

The subtle problem: some of the data files are MATLAB `.mat` workspaces, which
are **zlib-compressed**. A text search reports them perfectly clean while the
names sit inside, compressed. Anyone checking by eye — or with `grep` — would
conclude the job was done.

So `tools/audit_pii.py` decompresses `.mat` files and unpacks Office documents
(`.xlsx` files are zip archives) before searching, and fails the build on any
match. `deploy` requires both jobs to pass.

**The reasoning worth internalising:** a one-time cleanup is a state that decays.
The moment someone regenerates a workspace file, the names come back and nobody
notices. Automating the check converts "we cleaned it" into "it cannot regress".
Anything you care about staying true should be enforced by something that runs
without being remembered.

### HashRouter, and a constraint that leaks

**The problem.** A single-page app has multiple screens, and you want each to
have its own URL that survives a refresh and can be sent to someone. Normally the
URL would be `/vantage-com/methodology`. But GitHub Pages serves files: someone
opening that link directly makes the server look for a _file_ at that path, find
nothing, and return 404 — before any of your JavaScript loads.

**The fix.** Put the route after a `#`: `/vantage-com/#/methodology`. Everything
after `#` is never sent to the server (it was designed for jumping to a heading
within a page). The server is asked for the root page, which exists, and the app
reads the fragment itself.

The cost is a slightly uglier URL. The alternative — a `404.html` that redirects
back into the app — is a workaround with edge cases. We took the honest one.

**This is worth noticing as a pattern:** a hosting constraint reached all the way
into how URLs are shaped. Infrastructure decisions are rarely as separable from
application code as they first appear.

### One thing automation could not do

Repository **Settings → Pages → Source = "GitHub Actions"** has to be clicked by
a human, once. The workflow can build and upload the site, but it cannot grant
itself permission to publish. Without it, everything succeeds and nothing appears
— an unusually confusing failure, so it's recorded in a comment at the bottom of
`deploy.yml`.

---

## Part 6 — Git decisions

### Why the history was rebuilt

Git keeps every version of every file forever. That is the point of it. It also
means that deleting a name and committing does **not** remove the name — it is
still in the previous commit, permanently, and on a public repository it is
readable by anyone.

Since the riders' names were present from the first commit, no ordinary commit
could fix it. The fix was an _orphan branch_: a new branch with no parent, whose
first commit contains the current, cleaned files and nothing before them.

**What we didn't choose.** Tools like `git filter-repo` rewrite history in place,
preserving the sequence of commits. Better in general — you keep the development
narrative. Here the narrative was three commits long and the guarantee mattered
more than the story, so the simpler and more obviously correct option won.

### The near-miss worth recording

We built the clean branch, force-pushed it, made the repository public — and the
old branch was still there. Deleting it had been listed as an optional tidy-up.
It wasn't optional; it was the whole job. The names sat on a public branch until
it was noticed and removed.

The lesson generalises: _remediation isn't done when the fix exists, it's done
when the exposure is gone._ Verify the end state, not the steps.

---

## Part 7 — The parser (M3)

The first real code. It turns `.pose` file text into a typed structure. Three
decisions are worth explaining.

### Structure-of-arrays

A marker's trajectory could be stored as a list of points:

```ts
[{ time, x, y, z }, { time, x, y, z }, ...]   // array of structures
```

We store it the other way round:

```ts
{ time: Float64Array, x: Float64Array, y: Float64Array, z: Float64Array }
```

**Why.** Every downstream stage — spline fitting, peak finding, resampling —
works on _one axis against time_. With the first layout, each stage has to walk
the list and build a temporary array of just the values it wants. With the
second, it already has one.

This is the same reasoning behind a numpy array with columns rather than a list
of tuples, and `Float64Array` is close to a numpy `float64` array: fixed length,
contiguous in memory, holds only numbers.

### Per-marker timestamps

The single most important thing in this milestone.

The Vantage system does not photograph all eight markers at once. It samples them
in sequence, about 4.6 ms apart, so one "frame" actually spans about 32 ms. Each
sample in the file carries its own timestamp.

The obvious simplification is to give a frame one timestamp and drop the rest.
Nothing would visibly break. The foot — the fastest-moving marker, and the one
the crank-cycle detection depends on — would just be placed slightly wrong,
consistently, forever.

So the parser keeps all eight timelines, and there is a test that asserts they
are distinct and about 4.6 ms apart. **The test is really there to stop a future
reader "tidying up" what looks like redundancy.** Tests that encode _why_ a
design is non-obvious are some of the most valuable ones you will write.

### Failing loudly on missing calibration

```ts
const psoX = parseNumber(required('psoX'), '<psoX>');
```

`psoX`/`psoZ` are the pedal spindle offset — a per-session measurement of the
shoe, cleat and pedal stack. It would have been easy to default a missing value
to zero.

We don't, because assuming it was constant is exactly what put the original port
14 mm out. A defaulted zero produces a _plausible_ answer that is quietly wrong,
which is worse than an error, because nobody investigates a plausible answer.

**The general rule:** when a missing input would produce a believable but wrong
result, refuse to proceed. Reserve defaults for inputs where being wrong is
obvious.

### Error messages as a feature

```ts
throw new PoseParseError(`Frame ${f} is missing marker(s): ${missing.join(', ')}.`);
```

Not "invalid file". The frame, the marker, and what was expected. `PoseParseError`
is its own error type so the UI can distinguish "your file is malformed, here's
where" from "the app has a bug" and say something useful about each.

Eleven tests cover malformed input — each one differing from a known-good
synthetic file in exactly one respect, and each asserting on the _specific
message_, not merely that something was thrown. A test that only checks "it
threw" will happily pass when it throws for entirely the wrong reason.

---

## Part 8 — Resampling (M4)

This stage is where the skew the parser preserved actually gets removed. Every
marker is evaluated at a shared set of instants, so for the first time the eight
tracks describe the same moments in time.

### Decision: write the spline by hand

**What it is.** Interpolation is estimating a value between measured samples. A
*natural cubic spline* fits a separate cubic polynomial to each interval, chosen
so the curve and its first two derivatives are continuous where the pieces meet,
and so the curvature is zero at the two outer ends — that last condition is what
"natural" means, and it exists because a spline through `n` points is otherwise
underdetermined by two degrees of freedom.

**Why we wrote it ourselves.** Three reasons, in order of weight:

1. The Python reference was written longhand for this exact purpose, so the two
   can be compared line by line. The fixtures require agreement to six decimal
   places, and chasing a discrepancy across a library boundary is miserable.
2. A dependency's boundary behaviour would have to be verified anyway — exactly
   what it does at a knot, outside the range, with two points. By the time you
   have written tests for all that, you have done most of the work.
3. It's about eighty lines and the algorithm is stable and well understood.

**What we didn't choose.** A library. Reasonable in general; not here.

**Where I'd draw the line.** This is *not* an argument for writing everything
yourself. It applies when the code is small, the specification is exact, and you
have an independent oracle to check against. Rolling your own date parsing or
cryptography with the same reasoning would be a serious mistake.

### The algorithm, briefly

Finding the polynomials reduces to solving for the second derivative at each
knot, and that system is *tridiagonal* — each equation only involves a knot and
its two neighbours. So instead of a general matrix solve, the **Thomas
algorithm** does one forward sweep to eliminate below the diagonal and one
backward sweep to substitute.

That is O(n) rather than O(n³). At this size it hardly matters, but it is the
reason spline interpolation is cheap enough to re-run live while someone drags a
parameter slider — which is exactly what the UI will do.

### Decision: trim the grid rather than extrapolate

```ts
start = Math.max(...marker starts);
end   = Math.min(...marker ends);
```

Because the markers start at different times, there is a window at each end
covered by some markers but not all. We could extend the interpolation past the
last real sample of a marker — *extrapolation* — and keep those frames.

We don't. Extrapolated points are invented, and invented points at the start of
the capture would feed the crank-cycle peak detection that everything downstream
depends on. Losing about one frame at each end is the cheaper mistake.

**The general shape of this:** when a boundary is ambiguous, prefer discarding
real-but-incomplete data over synthesising data that was never measured. The
first loses precision; the second loses trustworthiness.

### The test that taught me something

I wrote a test asserting the spline is least accurate at both ends, because the
natural boundary condition forces zero curvature where the real signal is
usually curved. It failed — and the implementation was right.

On a sine sampled over `[0, 7]`, `sin''(0)` is exactly zero, so at the left end
the boundary condition happens to be *true* and there is no error at all. At the
right end `sin''(7) ≈ -0.66`, the condition is false, and that end carries the
worst error in the series — around sixty times the interior.

The test now asserts both halves of that, and the comment explains why it
matters little here: the grid is trimmed to the measured window, and the model
discards further frames later for the contralateral phase shift, so the affected
samples never reach the centre-of-mass calculation.

**Worth internalising:** a failing test is a disagreement, not a verdict. The
question is always *which* of the two is wrong. Here it was my expectation, and
the corrected test is more informative than the one I set out to write.

### Decision: check against something neither of us wrote

The fixtures prove the TypeScript agrees with the Python reference. That is
necessary and it is also **circular** — both were written by the same author
from the same derivation, so a misunderstanding would appear identically in
both and every test would pass.

So there is one extra test comparing the spline against **scipy's**
`CubicSpline(bc_type='natural')` on a small irregular dataset, to ten decimal
places. Scipy is an independent implementation that neither version influenced.

**The principle:** an oracle you derived from the thing you are testing cannot
find a shared misunderstanding. Somewhere in the chain you want a check whose
provenance is genuinely independent.

### A small numerical detail with a general lesson

Adding a thousand numbers of magnitude ~2000 in a plain loop accumulates about
4e-7 of rounding error. The fixtures are compared at 1e-6. The naive mean would
have *passed* — while sitting right on the edge of its own tolerance, one input
change away from a mysterious intermittent failure.

`src/model/stats.ts` uses **Neumaier compensated summation** instead: a second
accumulator tracks the low-order bits each addition discards and folds them back
at the end, holding the error near a single rounding no matter how many terms
there are.

**The lesson isn't "use Kahan summation".** It's that a check passing by a
factor of two is worth as much attention as one that fails. Tolerances that are
nearly exceeded are where flaky tests come from, and "it passed" is not the same
as "it is right".

---

## Part 9 — The body model (M5)

This is the milestone where the project stops being data plumbing and starts
being biomechanics. Input: eight markers down one side of a rider. Output: the
whole-body centre of mass. Everything in between is inference, and the
engineering question is how to make that inference **visible** rather than
hidden inside a number.

Four files:

| File                        | Job                                                     |
| --------------------------- | ------------------------------------------------------- |
| `src/model/anthropometry.ts` | The de Leva lookup tables and the shoe-mass correction. |
| `src/model/findPeaks.ts`     | Measuring the crank cycle.                              |
| `src/model/bodyModel.ts`     | Eight markers → a whole body, in space, per frame.      |
| `src/model/com.ts`           | Mass-weighted average of sixteen segments.              |

### Decision: split by what each part *is*, not by what runs together

The Python reference does all of this in one 150-line function, and it is
perfectly readable that way. I split it into four modules anyway.

**Why.** These four things fail differently and change for different reasons. The
lookup tables are data with no logic. Peak detection is a general-purpose
algorithm with nothing cycling-specific about it. The body model is a pile of
domain assumptions. The mass weighting is three lines of arithmetic. If they
share a file, a test failure tells you "the model is wrong"; separated, it tells
you *which* of those four things is wrong. Splitting also let me export the
segment endpoint table, which the viewer in M7 needs to draw the skeleton — it
would have stayed a local variable otherwise.

**What I didn't choose.** One `model.ts`. It would work, and if this were a
throwaway script I'd have done it. The cost only shows up on the second visit.

### The three inferences, and why each one is stated out loud

You cannot see the far side of the rider, their trunk, or their head. Each is
reconstructed:

1. **The other side of the body** — the measured side, replayed half a crank
   revolution later and mirrored across the midline.
2. **The trunk** — subdivided into three using de Leva's proportions and hung
   off the measured hip at the sacral angle.
3. **The head** — placed by a linear fit of head pitch against trunk angle from
   the original study's video.

Each is written into the module docstring in plain language, and each has a test
asserting the property it claims. The point isn't documentation for its own
sake. A fitter reading a CoM number needs to know which parts of it are measured
and which are assumed, and the only reliable way to keep that honest over time
is to make the assumptions executable.

### Decision: `{ left, right }` instead of the reference's `_r` suffix

The Python names the left side `hp` and the right side `hp_r`. I regrouped them
as `model.left.hp` and `model.right.hp`.

**Why.** The suffix scheme has no name for the thing you actually care about —
*which side was measured*. Every piece of code downstream needs to ask that, and
with the suffix scheme it has to reason about `viewedSide` and then build a
string. The port carries `model.measuredSide` and groups markers into two
records, so the question is answered by a field lookup.

The cost is a translation layer in the tests, since the fixtures use the old
names. That's a single ten-line function, stated once, and I judged it worth it.

### The thing I nearly got wrong: aliasing

Both sides of the body are the same measured signal, read through two windows
that are `delay` samples apart. Those windows **overlap**. The mirroring step
then reads the near side and writes the far side.

If the two windows shared memory rather than being copies, those writes would
land in samples the loop had not read yet. You would get a smooth,
plausible-looking, wrong rider — the worst failure mode there is, because
nothing looks broken.

In Python the trap is that slicing gives you a *view*, which is why the reference
carries an explicit `.copy()`. In TypeScript, `Float64Array.prototype.slice`
copies and `subarray` views, so writing `slice` is already correct — but "already
correct" by accident is not the same as correct on purpose. There is a test,
`leaves the measured side untouched by the mirroring`, which fails if anyone ever
optimises the copy away.

**The general lesson:** when a transformation reads and writes overlapping
regions of the same data, the aliasing question is a design decision, not an
implementation detail. Answer it in a comment and pin it with a test.

### A one-frame difference worth five lines of code

The contralateral delay is `round(mean_peak_spacing / 2)`. That lands exactly on
`.5` whenever the mean spacing is an even number of frames — and Python rounds
halves **to the nearest even integer** while JavaScript's `Math.round` rounds
them **up**. Same input, different answer, one frame apart.

One frame at 200 Hz is 5 ms, which is nothing physically. But it would make the
port disagree with its reference on some inputs and not others, and a
discrepancy you cannot reproduce on demand is far more expensive than one you
can. `roundHalfToEven` is five lines.

**The lesson:** "round" is not one operation. Neither is "sort", "%" on negative
numbers, or string comparison. When porting between languages, the boring
built-ins are where silent divergence lives.

### Finding: the reconstructed leg is sideways at the wrong moment

While writing the property tests I found a genuine inconsistency in the model —
inherited from the 2021 MATLAB, carried into the Python reference, and now
reproduced faithfully here.

The reconstructed side gets its fore-aft and vertical position from the measured
side **half a revolution ago**. That is the entire point of the phase shift. But
its *lateral* position is mirrored from the measured side **right now**, which is
the opposite phase. The far leg's sideways position belongs to a different part
of the pedal stroke than the rest of it.

Measured on the fixtures: up to 28 mm of error against a true lateral excursion
of about 30 mm — so the reconstructed knee's side-to-side motion is close to
anti-phase. Per-frame lateral centre of mass would move by up to 12 mm (RMS
7.7 mm) against a signal whose own standard deviation is 7.9 mm.

**What I did: nothing, deliberately.** The golden fixtures are the acceptance
target for this port. Changing the model *and* porting it in the same step means
that if the numbers come out wrong you cannot tell which change caused it. So it
is ported faithfully, pinned with a test that documents it and quantifies it, and
raised as a separate decision.

**Why it is defensible to leave for now:** the mean lateral CoM moves less than
0.15 mm, and `com2bb` — the number this tool exists to report — is fore-aft only
and completely untouched. The frontal-plane knee panel planned for M7 reads the
measured side only.

**The general lesson, and it's the one I'd most want to say in an interview:**
when you find a bug in the thing you are porting, resist fixing it in flight.
Land the port, prove it matches, then fix the bug as its own change with its own
before/after. Two changes at once is one change you can't verify.

The same reasoning applies to the female centre-of-mass table, where the left
forearm and hand differ from the right in a symmetric body model. Almost
certainly a transcription slip — but no fixture covers the female table, so
"correcting" it would be an unverifiable change to the model's output. It is
documented in `anthropometry.ts`, pinned by a test, and flagged for a decision.

### Decision: test physics, not just numbers

The fixture tests are exact and they are the acceptance criteria. But they only
ever say "the same as before". Alongside them are tests that say what must be
true of *any* centre of mass:

- It lies inside the bounding box of the segment centres — it is a convex
  combination, so this is not optional. Catches a sign error, a fraction above 1,
  or masses that don't sum to 1.
- With no shoes, it does not depend on rider mass at all, because the fractions
  are relative. This pins the shoe correction as the **only** route by which
  absolute mass enters the model.
- Heavier shoes move it toward the feet — by millimetres, not centimetres.
- It sits between the hip and the shoulder, as it must for a seated rider.
- Segment lengths are anatomically plausible: thigh 300–550 mm, and so on. This
  is the cheapest check that the endpoint table is wired up correctly, and unlike
  the fixtures you can read it without a reference implementation to hand.

**The principle:** fixture tests tell you the code still does what it did.
Property tests tell you what it does is *possible*. You want both, and only the
second kind survives a deliberate change to the model.

Two of these caught real things while I was writing them, and one — segment
lengths — caught a 0.07 mm left/right difference I had assumed would be exactly
zero. Tracking that down is what surfaced the phase inconsistency above.

### Wiring checks

Every parameter exposed in the UI has a test proving it changes the output:
sacral angle moves the trunk, breadths widen the body, the sex table changes the
subdivision but *not* the measured trunk length.

A control that silently does nothing is worse than one that is missing, because
the user believes they have accounted for something they haven't. These tests
cost about a line each.

---

## Part 10 — Finding the bottom bracket (M6)

The centre of mass is now a position in the capture's own coordinate frame,
which is an arbitrary origin somewhere in the room. To be useful it has to be
stated **relative to the bike** — specifically to the bottom bracket, the axle
the cranks turn on and the one genuinely fixed point of the whole machine.

Vantage doesn't record it. But the pedal spindle orbits it once per revolution,
so fit a circle to the spindle's path and the centre is the bottom bracket.

This is my favourite part of the model, because the geometry gives you something
for free.

### The free sanity check

The fit returns a centre *and* a radius. We only need the centre. But the radius
is the crank length — and cranks come in a handful of standard sizes between 165
and 175 mm.

So there is a quantity the pipeline produces, doesn't use, and can be checked
against the physical world. If the spindle offset were applied in the wrong
frame, or the marker coordinates were scaled wrongly, or the foot-to-heel vector
were reversed, the centre would move somewhere plausible-looking and nothing
would complain — but the radius would come out as 300 mm, or 40. There is a test
asserting it lands between 160 and 185.

**The general principle, and it generalises well beyond this project:** when a
calculation is over-determined, don't discard the surplus. The parts of a result
you don't need are often the only independent check you have on the parts you
do. Look for them.

### Decision: Pratt's fit, not the obvious one

The obvious algebraic circle fit (Kåsa) minimises a convenient algebraic
quantity and has a closed-form solution. It is also badly biased when the points
cover only part of a circle — it pulls the radius in.

A full pedal stroke *is* a complete circle, so on clean data Kåsa and Pratt
agree and the simpler one would do. Pratt earns its place on the captures where
that doesn't hold: a rider who stops pedalling partway through, or a foot marker
that drops out through part of the stroke, leaves an arc. There is a test fitting
a quarter arc and recovering the radius to six decimal places.

**What I didn't choose.** A true geometric fit — minimising the actual distance
from each point to the circle — is more accurate again, but needs iteration from
a starting guess and can fail to converge. Pratt is what the MATLAB used, it's
closed-form apart from one well-behaved Newton solve, and the fixtures are stated
against it.

### Decision: test the maths against trigonometry, not the fixtures

Same principle as the spline in M4, applied again. The fixture tests prove the
TypeScript agrees with the Python. The circle-fit tests construct circles from
`sin` and `cos` with a known centre and radius, and check the fit recovers them.

That oracle has nothing to do with the algorithm being tested. It also catches a
class of error the fixtures structurally cannot: both implementations sharing a
misunderstanding. Two more in the same spirit — the fit is unchanged by
translating the data, and unchanged by rotating it. Those are true of *any*
correct circle fit, and they need no reference implementation to state.

### A numerical detail: centre the data first

The moments the fit is built from involve differences of similar large numbers.
Marker coordinates sit hundreds of millimetres from the origin, and squaring them
makes it worse — so the fit subtracts the centroid, works near zero, and adds it
back at the end.

This is the same family of problem as the compensated summation in M4:
**catastrophic cancellation**, where subtracting two nearly equal large numbers
throws away most of the significant digits of the answer. The fix is nearly
always the same shape — move the origin to where the data is.

There's a test for it: fitting a circle centred at (−4241.5, 4005.1), which is
where the real data lives.

### Decision: one `analyse()` function over the whole pipeline

`src/model/analyse.ts` runs all five stages and returns every intermediate:

```
text → parse → resample → body model → centre of mass → bottom bracket
```

**Why.** The UI needs a single thing to call, and the viewer needs the
intermediates to draw — the skeleton, the spindle path, the segment centres.
Returning them all costs nothing (they already exist) and means the drawing code
never recomputes anything.

**Why not compute lazily**, only what the UI asks for? Because the stages are
strictly sequential and the whole chain runs in a few milliseconds. Laziness
would buy nothing and add a way for the display to disagree with the number.

The wiring is stated once, in one place, and the pipeline test asserts that every
parameter a fitter can change actually reaches the answer.

---

## Glossary

| Term               | What it means here                                                                       |
| ------------------ | ---------------------------------------------------------------------------------------- |
| **bundler**        | Tool that combines many source files into few browser files. Compiler + linker, roughly. |
| **CI**             | Continuous Integration — checks that run automatically on every push.                    |
| **client-side**    | Runs in the visitor's browser, not on a server.                                          |
| **component**      | A function returning a description of part of the UI.                                    |
| **dependency**     | A package the project uses.                                                              |
| **DOM**            | The browser's live tree of page elements.                                                |
| **fixture**        | Saved known-correct data used as a test's answer key.                                    |
| **JSX**            | HTML-like syntax inside JavaScript; compiles to function calls.                          |
| **linter**         | Tool that flags likely mistakes.                                                         |
| **lockfile**       | Records exact installed versions for reproducibility.                                    |
| **npm**            | Node's package manager. `pip`/`conda`, roughly.                                          |
| **SPA**            | Single-Page Application — one HTML file, screens swapped by JavaScript.                  |
| **static hosting** | Server that only hands over files and runs nothing.                                      |
| **transpile**      | Translate source to source — TypeScript to JavaScript.                                   |
| **tree shaking**   | Dropping code that is imported but never used.                                           |
| **typed array**    | Fixed-length numeric array, e.g. `Float64Array`. Like a numpy array.                     |

---

_Sections for M7 (UI and animation) and M8 (deployment) are added as each
lands._
