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

_Sections for M4 (resampling), M5 (segment model), M6 (bottom bracket), M7 (UI
and animation) and M8 (deployment) are added as each lands._
