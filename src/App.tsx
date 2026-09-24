import {ExternalLink} from './components/ExternalLink';
import {SiteHeader} from './components/SiteHeader';
import {profile, projects, publications, researchAreas, researchOutputs} from './content/siteContent';
import type {Publication} from './content/types';

const PublicationRow = ({item}: {item: Publication}) => (
  <li className="publication-row">
    <div className="publication-year">{item.year}{item.status && <span className="status">{item.status}</span>}</div>
    <div>
      <p className="publication-journal">{item.journal}</p>
      <h3>{item.doi ? <ExternalLink href={`https://doi.org/${item.doi}`}>{item.title}</ExternalLink> : item.title}</h3>
      <p className="publication-authors">{item.authors}</p>
    </div>
  </li>
);

export const App = () => {
  const selected = publications.filter((item) => item.authors.startsWith('Wang'));
  const collaborative = publications.filter((item) => !item.authors.startsWith('Wang'));
  return (
    <>
      <a className="skip-link" href="#main-content">Skip to content</a>
      <SiteHeader />
      <main id="main-content">
        <section className="hero section-shell" id="top" aria-labelledby="hero-title">
          <p className="eyebrow">Rock rheology. Experimental petrology. Mineral physics.</p>
          <h1 id="hero-title">Xiong Wang.</h1>
          <p className="hero-tagline">Small-scale experiments.<br />Deep-Earth questions.</p>
          <p className="hero-intro">I explore how rocks deform—and what that tells us<br className="desktop-break" /> about the strength and structure of the lithosphere.</p>
          <p className="hero-affiliation">Assistant Researcher · {profile.institution}</p>
          <div className="hero-actions">
            <a className="button" href={`mailto:${profile.email}`}>Get in touch</a>
            <a className="text-link" href="#publications">Explore my work <span aria-hidden="true">↗</span></a>
          </div>
          <figure className="landscape">
            <picture>
              <source media="(max-width: 600px)" srcSet="/assets/xiong-wang/field-mobile-1200.avif" type="image/avif" />
              <source srcSet="/assets/xiong-wang/field-2400.avif" type="image/avif" />
              <img src="/assets/xiong-wang/field-2400.webp" alt="Coastal cliffs, exposed rock and the ocean in a field photograph" width="2400" height="1350" fetchPriority="high" />
            </picture>
            <figcaption>From the natural world to the laboratory.</figcaption>
          </figure>
        </section>

        <section className="section section-shell" id="research" aria-labelledby="research-title">
          <header className="section-heading"><p className="eyebrow">Research</p><h2 id="research-title">Understanding Earth.<br /><span>One grain at a time.</span></h2>
            <p>{profile.introduction}</p></header>
          <div className="research-grid">{researchAreas.map((area) => (
            <article className="research-area" key={area.index}>
              <span className="area-index">{area.index}</span><h3>{area.title}</h3><p>{area.summary}</p>
            </article>
          ))}</div>
          <p className="methods-line"><span>Tools of inquiry</span> High-pressure experiments · Synchrotron ultrasound · EBSD / MTEX · Phase-equilibrium modelling</p>
        </section>

        <section className="section surface" id="publications" aria-labelledby="publications-title">
          <div className="section-shell reading-shell">
            <header className="section-heading"><p className="eyebrow">Selected publications</p><h2 id="publications-title">A closer look.</h2><p>Experimental insights into deformation, seismic anisotropy and the deep crust.</p></header>
            <ol className="publication-list">{selected.map((item) => <PublicationRow item={item} key={item.title} />)}</ol>
            <details className="disclosure"><summary>Collaborative publications <span>{collaborative.length}</span></summary><ol className="publication-list">{collaborative.map((item) => <PublicationRow item={item} key={item.title} />)}</ol></details>
            <details className="disclosure"><summary>Open data & supporting materials <span>{researchOutputs.length}</span></summary>
              <ul className="output-list">{researchOutputs.map((output) => <li key={output.doi}><span>{output.year} · {output.type}</span><ExternalLink href={`https://doi.org/${output.doi}`}>{output.title}</ExternalLink></li>)}</ul>
              <p className="small-note">Datasets, supplementary materials and preprints are separate from journal articles.</p>
            </details>
            <div className="section-link"><ExternalLink href={profile.links[0].href}>View Google Scholar</ExternalLink></div>
          </div>
        </section>

        <section className="section section-shell reading-shell" id="projects" aria-labelledby="projects-title">
          <header className="section-heading"><p className="eyebrow">Funded research</p><h2 id="projects-title">The next questions.</h2><p>Principal-investigator projects, from crustal strength to the architecture of cratons.</p></header>
          <div className="project-list">{projects.map((project) => <article className="project" key={project.title}>
            <p className="project-period">{project.period}</p><div><p className="project-funder">{project.funder}</p><h3>{project.title}</h3><p className="project-meta">{project.role}{project.grant && ` · ${project.grant}`}{project.status && ` · ${project.status}`}</p></div>
          </article>)}</div>
        </section>

        <section className="section-shell" id="code" aria-labelledby="code-title">
          <div className="code-panel"><div><p className="eyebrow">AIMER / Research code</p><h2 id="code-title">Ideas into methods.<br /><span>Methods into code.</span></h2><p>Research scripts for deformation-mechanism maps, experimental data reduction and mineral physics. Built with MATLAB, Python and AI-assisted workflows.</p><ExternalLink className="text-link" href="https://github.com/xiongwang3781/xiongwang3781.github.io/tree/main/AIMER">Explore the repository</ExternalLink></div>
          <div className="code-list"><p className="code-list-label">Inside the research toolkit</p><a href="https://github.com/xiongwang3781/xiongwang3781.github.io/blob/main/AIMER/Deformation_mechanism_map_ol.m" target="_blank" rel="noreferrer"><span>01</span> Olivine deformation maps ↗</a><a href="https://github.com/xiongwang3781/xiongwang3781.github.io/blob/main/AIMER/Griggs_data_reduction_cug_v2.m" target="_blank" rel="noreferrer"><span>02</span> Experimental data reduction ↗</a><a href="https://github.com/xiongwang3781/xiongwang3781.github.io/blob/main/AIMER/Diffusion_time_fitting.m" target="_blank" rel="noreferrer"><span>03</span> Diffusion-time fitting ↗</a><p className="small-note">Evolving research scripts, not a packaged software product.</p></div></div>
        </section>

        <section className="section section-shell profile-grid" id="profile" aria-labelledby="profile-title">
          <div className="profile-portrait"><picture><source srcSet="/assets/xiong-wang/profile-640.avif" type="image/avif" /><img src="/assets/xiong-wang/profile-640.webp" alt="Xiong Wang" width="358" height="441" loading="lazy" /></picture><p>Xiong Wang <span lang="zh">王雄</span></p></div>
          <div className="profile-copy"><p className="eyebrow">About & contact</p><h2 id="profile-title">Let’s connect.</h2><p className="profile-role">{profile.role}<br />{profile.institution}</p><p>I investigate the physical properties of rocks through laboratory experiments, microstructural analysis and computational tools. I welcome collaborations that connect mineral-scale processes with the dynamics of the lithosphere.</p>
          <div className="career"><p><span>2024 — present</span> Assistant Researcher, CUG (Wuhan)</p><p><span>2020 — 2023</span> Postdoctoral Researcher, then Senior Research Scholar, SUSTech</p><p><span>2015 — 2020</span> PhD in Geology, CUG (Wuhan)</p></div>
          <p className="small-note">Research visits: ENS Paris · Montpellier · Macquarie · UC Riverside</p>
          <div className="contact-actions"><a href={`mailto:${profile.email}`}>{profile.email}</a><a href={profile.cvHref}>Request my CV <span aria-hidden="true">↗</span></a></div>
          <div className="profile-links">{profile.links.map((link) => <ExternalLink key={link.label} href={link.href}>{link.label}</ExternalLink>)}</div></div>
        </section>
      </main>
      <footer className="site-footer section-shell"><p>© 2026 Xiong Wang</p><p>Experimental perspectives on a dynamic Earth.</p><a href="#top">Back to top ↑</a></footer>
    </>
  );
};
