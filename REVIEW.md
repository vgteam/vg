# Instructions for Automated Code Review

Please review the changeset.

- Don't report things that the tests and linting systems are going to catch anyway.
- If the changes appear to themselves be automatically generated, pay special attention to the comments. Comments need to:
    - Successfully communicate what a future human developer will need to know.
    - Be understandable to a person with a working memory size of 7.
    - Not include pragmatically infelicitous or irrelevant material, or other pitfalls of automatically generated comments, such as (BUT NOT LIMITED TO):
        - Suspiciously specific denials.
        - Suspiciously sepcific phrasing, such as:
            - "one" where "a" would be better
        - References to other parts of the code that are not needed, or that exist because the author felt like this is the place to include a see-also note and then cast about for what to point it at.
        - Going on tangents.
        - Listing things to avoid explaining concepts.
        - Cramming lots of ideas into single sentences or phrases, often to the point that they crumple and unusual things end up in subject positions or at the ends of sentences.
        - Abusing common nouns and verbs ("gate", "own", "one", "block", "decide") to pack ideas together where project-specific terminology or more descriptive phrasing would be better.
        - Convoluted or confusing syntactic structure, with clauses embedded in other phrases in a way that a human would be unlikely to write.
        - Not using negative polarity items when they would be appropriate (something like "gets no assignment" instead of "doesn't get assigned to any bucket").
        - Punting by referencing something else elsewhere instead of describing actual requirements or promises about the input or output.
        - Quoting particular statistics from the development process in the comments.
        - Being in conversation with a chat log, development or testing environment, plan document, or set of review comments that will not be known to the eventual reader.
- Design decisions need to be design decisions a human would make. Look out for:
    - Fake ideas, where a class does not really represent a domain model concept but is just a bag of fields that the code found convenient to pass around together.
    - Circular concepts, where a method takes or returns a class and the class is just whatever is taken or returned by the method.
    - Over-engineering.
    - A proliferation of static or anonymous-namespace helpers.
    - Adding new types or functions where semantic search would reveal that similar ideas already exist and could have been adapted. There ought to be a "semble" semantic code search that agents can run (or should have already run before submitting the PR). vg is a pretty big codebase, so most utilities and helpers likely exist already in some form. Utilities and helpers that don't already exist probably want to be next to similar ones in the appropriate headers so that they can be re-used later.
    - Things with so many moving parts that they are not understandable to humans.
    - Classes that don't have good analogies to social or mechanical systems, and are therefore difficult for humans to use their analogy-based brains on.

Make sure that code outside of `artifacts/` is human-legible. Inside `artifacts/`, it is OK for the code to be primarily intended for manipulation by machine and only secondarily for reading by humans, but feel free to suggest improvements there anyway.

Make sure that all code is original or properly cited! If any text or code looks familiar, try and figure out where it might have come from, and require that it be cited and properly licensed. If a nonobvious technique being used is already attested in the StackOverflow dataset or on a blog somewhere, it needs to be attributed.

You should have access to some skills that might be useful for reviewing code, and may have other examples or kinds of comment or design problems that should be disallowed.


