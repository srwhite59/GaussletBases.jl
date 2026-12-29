# Rules for work on GaussletBases

*In force since December 28, 2026. Only Steven White changes these rules (rule 1).*

GaussletBases is the home of gausslet bases and the Hamiltonians that go with them. It serves Steven White's research, his agents, and anyone who wants to get going with gausslets, above all to do something new. Its goals are in `GOALS.md`.

A *change* below is a branch with one purpose. It is pushed, tested on GitHub, checked, and merged into `main` with a description.

## Who decides

1. **Steven decides** the goals, new directions, these rules, the text of his papers, any change to a published number, and each release. Before a release he gets half a page in plain language: what is new, what was removed, which numbers moved, and which problems and directions the agent in charge would look at next. The rules change only in a change of their own.
2. **One agent is in charge** of the library at a time. It decides everything else, writes the changes or has them written, and answers for the result. It brings Steven recommendations, not questions about code or git.
3. **A second agent checks every change of the source or the tests.** It did not write the change. It reads the whole change and sends back code that is unclear, unneeded or already there. It decides whether a number can move. If none can, one calculation must agree before and after. If one can, it recomputes the result another way: from the paper's formula, by an exact case or with a program that neither the library nor the author supplied. The description records what it computed and what it got. Reading alone is not enough, and neither is a matching number.
4. The agent in charge commits, pushes and merges. It merges a change only when the whole suite of tests has passed and, for source or tests, the second agent agrees in writing. It makes a release only when Steven has approved it.

## What belongs in the library

5. Everything tied to the bases belongs here. HF-DMRG, full CI, coupled cluster and DMRG do not. Small solvers serve a construction or a test: Hartree–Fock and two electrons.
6. New developments come from projects outside the library, often with other agents. The agent in charge reads their reports, without interfering, and tells them early what the library offers and what it will need. A development comes in when it has proved itself against exact or independent results, also on cases that were not used to make it, and Steven agrees. It brings its tests, its documentation and an example, and leaves its trials behind.

## Before writing code

7. The paper is the specification. Name the equation in the function's documentation. If the paper is unclear or disagrees with the code, stop and tell Steven.
8. Look for an existing function first, and use it.
9. Before you change or remove a function, search for programs that call it: in `codexhome/work/`, in `Dropbox/Papers/`, and in the library's own `bin`, `examples` and `test`. Include calls through a renamed module and names that are looked up while a program runs.

## Protecting results

10. The tests in `test/published/` hold the published numbers, or the right ones where the errata page corrects a paper. A change that moves one of them is wrong until Steven says otherwise.
11. A numerical change comes with a test that fails without it. The test compares with an exact value, a published value or an independent calculation. Comparing a function with its own earlier output shows only that it changed.
12. Never loosen a tolerance or drop a case to make a test pass. A stored value may change only when an independent calculation shows that it is wrong, and the description shows that calculation. If the goal cannot be met, change nothing and tell Steven.
13. Never give a wrong number quietly. If the input is outside what the code can do, stop with a message that says so. Do not ignore an option, drop part of an input file, replace a requested size with another one, or catch an error only to go on.
14. An iterative solver returns whether it converged, and its caller checks.
15. Before you interpret an energy, look at the construction: the box, the spacings, the number of functions in each region, the shapes of the shells, and any warning.
16. When a repair or a new default changes a number, find out which published numbers and which current projects used the old one, and tell Steven. The changelog says which numbers move and by how much. A paper that is not published yet gets corrected. A numerical error in a published paper goes on the errata page of the manual: the printed number, the right one and the cause. Steven sees each entry before it is public.

## Lessons of the method

`docs/src/developer/numerical_lessons.md` gives the reasons for these.

17. Each block of a Cartesian basis stays in its own region, so blocks do not overlap. Never orthogonalize the whole basis.
18. The two-index interaction does not transform like a one-electron matrix. To pass from functions i to contracted functions f, multiply V on each side by C_if w_i/w_f, where w is the integral of a function. Do not rotate V.
19. Carry orbitals from one orthonormal basis A to another, B, with the overlap between the two alone: C_B = S_BA C_A.
20. A Gaussian sum in three dimensions is a sum of products, not a product of sums.
21. Choose residual Gaussians on each atom separately and merge them once. Take their centers and widths from the merged functions. The way they are made orthogonal, and which Gaussians are left out, must not change with the geometry, or the energy jumps.
22. Use one Gaussian expansion of 1/r throughout a Hamiltonian, and state its range. The screening potential of an atom keeps its own shorter fit, as in the paper.
23. If an overlap matrix has very small eigenvalues, leave out functions until no such eigenvalue remains, or stop. Do not raise the eigenvalues. Report the threshold, because an energy can depend on it.
24. Unlike nuclei have different core spacings. To repeat a paper, give the spacings explicitly, because the defaults have changed.
25. Real spherical harmonics have one sign convention in the library. Write it into every file that depends on it. If the content of a file changes its meaning, give the format a new name, so that older programs refuse it.

## Writing code

26. One way to do each thing. When something new replaces something old, the old goes in the same change, or at a release that the changelog names.
27. Use the papers' names. Define any other name where it first appears.
28. Write small functions with plain arguments and small results with named fields. Do not carry status words, notes about the calculation, or fields that nothing reads.
29. Write for the cases we have and for the goals, not for cases we may have some day.
30. Say in a comment why, when the reason is not plain from the code.
31. Before and after a change to an inner loop, measure time and memory. Production matrices come from one-dimensional tables, not from three-dimensional quadrature.
32. Keep data that grow with the basis in vectors and matrices, never in tuples. Otherwise Julia compiles new code for every basis size.
33. A public function has documentation, a short example that the tests run, and a numerical test. A new private function starts with an underscore. If a program outside the library needs one, make it public under a clear name.

## Tests

34. Run the group that covers your change while you work, and the whole suite before a merge: `julia --project=. -e 'using Pkg; Pkg.test()'`.
35. Every group of tests that takes under ten minutes runs on GitHub with every change. The longer ones run every week and before each release, and the agent in charge reads the result. No test is skipped without a message.
36. Do not test wording, names of internal fields or the layout of documents.

## Newcomers

37. The page of first steps leads from the installation to an energy and on to a calculation of one's own. Before each release a fresh agent that has never seen the library plays a newcomer. With the public documents and functions alone it follows the page, and then builds something that no example shows. Its result is compared with an independent one, and whatever stopped or misled it is repaired first.
38. When somebody outside asks a question or sends a change on GitHub, check it like any other and draft the answer. Steven sees the answer before it is posted.

## Documents

39. Four documents for developers: the goals, one page on how the code is organized, the numerical lessons, and the changelog. An older note stays only while it alone explains code that has no comments yet. The manual is for users.
40. The record of a change is its description in git: what was wrong or missing, what is true now, how it was checked and which numbers move. Keep no logs, permits, plans or handover notes in the repository.
41. Change the documents together with the code they describe.
42. Write to Steven, and in the manual, in plain language: what a thing is before its details, and no names that only the code knows.

## Watching quality and size

43. Every description shows, before and after: lines of source, lines of developer documents, number of public functions and test time. There is no limit. If source grows by more than 500 lines, one plain sentence says what for.
44. Each release repeats that table for Steven, next to the release before it, with the number of new programs that had to call private functions or copy library code. If the source grows by more than 2,000 lines between releases, tell him at once, and say what for.
45. Before each release a fresh agent reviews everything that changed since the last one. Once a year several fresh agents read the whole library against the papers, as in December 2026.
46. Removing unused code is always welcome. Say how you searched for its users. Keep the checks on rank, orthogonality, symmetry and input.

## Git and releases

47. Work in a clone outside Dropbox, on a branch. Keep Julia environments and scratch files out of Dropbox.
48. Never rewrite the history of `main` or move a tag.
49. A commit becomes a release when all tests, the newcomer's test (rule 37) and the review (rule 45) are done and what they found is repaired. Then it gets its tag and its changelog. Papers cite the release they used.
50. Keep Julia up to date. At the start of each month and before each release, look for a new version and run the whole suite with it. If a number changes, find out why. If all agree, move GitHub's tests to it, and both Macs when no calculation is running. A new version such as 1.14 starts with an empty default environment, so carry the packages over first and load them all. Keep the previous version installed.
51. Programs that produce results for a paper load a release or a fixed commit, never a working folder, and record which one.

## Long calculations

52. Print the process number at the start and write a log. Stop only programs you started.
53. Share the computer: ask before you use more than 16 GB or half of the processors.
