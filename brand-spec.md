# Xiong Wang — Academic homepage

## Brief and direction

September 2026 redesign: a concise English academic homepage for international peers, inspired by Apple's typographic hierarchy, generous space, restrained surfaces and clear actions. Mode: visual overhaul, preserving existing section anchors and research links. Not an Apple replica. Latest supplied CV is the biographical baseline.

## Design system

- White #ffffff; section surface #f5f5f7; ink #1d1d1f; secondary #626267; links #0066cc.
- Self-hosted Archivo with system sans fallback. Large centered hero, left-aligned research content.
- 1120px maximum width; 960px reading sections; 24–64px responsive side spacing.
- 8px spacing rhythm; 18–28px photographic/panel corners; no shadows or gradients.
- Quiet compact navigation, one primary email CTA. Real field photograph and supplied portrait.
- Low visual density, minimal ornament, no decorative looping animation. Existing Remotion sources remain available but are not imported into the page.

## Content and safeguards

- Current appointment: Assistant Researcher, School of Geophysics and Geomatics, CUG (Wuhan).
- First-author papers visible; collaborative papers and open outputs expandable.
- Accepted GSA Bulletin paper explicitly labelled; no DOI invented. 2027 grant explicitly upcoming.
- Display project dates rather than carrying over inconsistent in-progress labels.
- No birthday, phone number, citation statistics or unsupported metrics.
- Request-CV email replaces the stale public download link; supplied private DOCX is not copied to public assets. Older PDF asset retained as historical material, not linked as current.
- Existing MATLAB/Python research files remain untouched.

## Accessibility and responsive behavior

Native anchors and details, skip link, visible keyboard focus, labelled mobile menu, image alternatives, reduced-motion-aware scrolling. Four research columns become two; publication rows and profile stack on mobile. Hero image has reserved space to avoid layout shift.

## Verification scope

Run ESLint and production TypeScript/Vite build. Local preview only for this redesign; deployment is a separate action. No claim of new independent bibliographic verification: publication additions and appointment details follow the supplied CV.
