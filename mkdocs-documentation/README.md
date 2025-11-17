# Doxorubicin Meta-Analysis Pipeline Documentation

## Quick Start for Lab Members

Hey team! Here's the documentation for our doxorubicin meta-analysis pipeline modules. Follow these steps to get the documentation running on your machine.

### 🚀 Fastest Setup (3 minutes)

1. **Clone this repository**
```bash
git clone https://github.com/chenlab/doxorubicin-pipeline
cd doxorubicin-pipeline
```

2. **Run the setup script**
```bash
./setup_docs.sh
```

This will install everything and start a local preview server.

3. **View the documentation**
Open http://127.0.0.1:8000 in your browser

That's it! 🎉

---

### 📚 What's Documented

- **Module 01**: Differential Expression Analysis
  - How to run EdgeR analysis on ARCHS4 data
  - Parameter configurations
  - Output file formats

- **Module 02a**: Spearman Correlation Analysis  
  - Correlation between DE profiles
  - Visualization methods

- **Module 02b**: Jaccard Similarity Analysis
  - Gene set overlap calculations
  - Clustering approaches

- **Module 02c**: GSEA Hallmark Pathway Analysis
  - Pathway enrichment analysis
  - Cross-comparison integration

---

### 💻 Manual Setup (if script doesn't work)

```bash
# Install Python packages
pip install mkdocs mkdocs-material

# Serve documentation locally
mkdocs serve

# Open browser to http://127.0.0.1:8000
```

---

### 📝 Adding Your Own Documentation

1. Edit markdown files in the `docs/` folder
2. Your changes appear instantly with live reload
3. Push to GitHub to update the online version

Example - documenting a new module:
1. Create `docs/modules/module03-your-analysis.md`
2. Add to `mkdocs.yml` navigation
3. Write your documentation in Markdown
4. Preview with `mkdocs serve`

---

### 🌐 Online Version

Once deployed, access the documentation at:
https://chenlab.github.io/doxorubicin-pipeline/

---

### 📁 Repository Structure

```
doxorubicin-pipeline/
├── docs/                  # Documentation markdown files
├── MODULES/              # R analysis scripts
├── DATA/                 # Input/output data
├── RESULTS/              # Analysis results
├── mkdocs.yml            # MkDocs configuration
└── setup_docs.sh         # Quick setup script
```

---

### 🆘 Need Help?

- **Documentation issues**: Check `docs/deployment-guide.md`
- **Pipeline questions**: See module-specific docs
- **Still stuck?**: Message the Slack channel or open a GitHub issue

---

### 🔄 Keeping Documentation Updated

When you modify a module:
1. Update the corresponding `.md` file in `docs/`
2. Commit and push your changes
3. GitHub automatically rebuilds the site

---

### 👥 For Lab Members New to MkDocs

MkDocs is super simple:
- Write in Markdown (like README files)
- Automatic navigation generation
- Built-in search
- Mobile-friendly
- Dark/light theme toggle

No need to learn HTML/CSS!

---

### 📋 Checklist for Each Module

When documenting your module, include:
- [ ] Purpose and overview
- [ ] Input file requirements
- [ ] Key parameters to adjust
- [ ] Expected outputs
- [ ] Common troubleshooting
- [ ] Example code snippets
- [ ] Performance considerations

---

Made with ☕ by the Chen Lab @ MSU
