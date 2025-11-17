# Deploying to GitHub Pages

This guide will help you deploy your MkDocs documentation to GitHub Pages with automated builds using GitHub Actions.

## Prerequisites

- GitHub repository for your project
- MkDocs installed locally for testing
- Basic familiarity with Git

## Step 1: Install MkDocs Locally

```bash
# Install MkDocs and Material theme
pip install mkdocs mkdocs-material mkdocstrings pymdown-extensions

# Test locally
mkdocs serve
# Visit http://127.0.0.1:8000 to preview
```

## Step 2: Create GitHub Actions Workflow

Create `.github/workflows/deploy-docs.yml` in your repository:

```yaml
name: Deploy MkDocs to GitHub Pages

on:
  push:
    branches:
      - main
    paths:
      - 'docs/**'
      - 'mkdocs.yml'
      - '.github/workflows/deploy-docs.yml'
  workflow_dispatch:

permissions:
  contents: write
  pages: write
  id-token: write

jobs:
  build-deploy:
    runs-on: ubuntu-latest
    steps:
      - name: Checkout repository
        uses: actions/checkout@v4
        with:
          fetch-depth: 0  # Fetch all history for git info

      - name: Setup Python
        uses: actions/setup-python@v5
        with:
          python-version: '3.11'

      - name: Install dependencies
        run: |
          pip install mkdocs mkdocs-material
          pip install mkdocstrings mkdocstrings-python
          pip install pymdown-extensions
          pip install mkdocs-mermaid2-plugin

      - name: Build documentation
        run: mkdocs build

      - name: Deploy to GitHub Pages
        uses: peaceiris/actions-gh-pages@v3
        with:
          github_token: ${{ secrets.GITHUB_TOKEN }}
          publish_dir: ./site
          publish_branch: gh-pages
          user_name: 'github-actions[bot]'
          user_email: 'github-actions[bot]@users.noreply.github.com'
          commit_message: 'Deploy MkDocs site to GitHub Pages'
```

## Step 3: Repository Structure

Organize your repository like this:

```
your-repo/
├── .github/
│   └── workflows/
│       └── deploy-docs.yml
├── docs/
│   ├── index.md
│   ├── getting-started.md
│   ├── modules/
│   │   ├── module01-de-analysis.md
│   │   ├── module02a-spearman.md
│   │   ├── module02b-jaccard.md
│   │   └── module02c-gsea.md
│   └── ...
├── MODULES/
│   ├── MODULE_01_Differential_Expression_Analysis.r
│   ├── MODULE_02a_Spearman_Correlation_Analysis.r
│   ├── MODULE_02b_Jaccard_Similarity_Analysis.r
│   └── MODULE_02c_GSEA_Hallmark_Pathway_Analysis.r
├── mkdocs.yml
└── README.md
```

## Step 4: Enable GitHub Pages

1. Go to your repository on GitHub
2. Navigate to **Settings** → **Pages**
3. Under **Source**, select **Deploy from a branch**
4. Choose **gh-pages** branch and **/ (root)** folder
5. Click **Save**

## Step 5: Initial Deployment

```bash
# Add all documentation files
git add docs/ mkdocs.yml .github/

# Commit changes
git commit -m "Add MkDocs documentation"

# Push to main branch
git push origin main
```

The GitHub Action will automatically:
1. Build the MkDocs site
2. Deploy to the `gh-pages` branch
3. Make it available at: `https://YOUR-USERNAME.github.io/YOUR-REPO-NAME/`

## Step 6: Custom Domain (Optional)

To use a custom domain:

1. Create `docs/CNAME` file with your domain:
```
docs.yourproject.org
```

2. Configure DNS settings with your domain provider:
   - For apex domain: A records pointing to GitHub's IPs
   - For subdomain: CNAME record pointing to `YOUR-USERNAME.github.io`

3. Enable custom domain in repository settings

## Manual Deployment (Alternative)

If you prefer manual deployment:

```bash
# Build the site
mkdocs build

# Deploy to GitHub Pages
mkdocs gh-deploy --force
```

## Updating Documentation

After initial setup, updating is simple:

1. Edit markdown files in `docs/`
2. Commit and push changes
3. GitHub Actions automatically rebuilds and deploys

```bash
# Make your changes
git add docs/
git commit -m "Update documentation"
git push
```

## Advanced Configuration

### Private Repository

For private repositories, add in `mkdocs.yml`:

```yaml
site_url: https://YOUR-USERNAME.github.io/YOUR-REPO-NAME/
use_directory_urls: false  # Important for private repos
```

### Multiple Versions

To maintain multiple documentation versions:

```yaml
# In mkdocs.yml
extra:
  version:
    provider: mike
    default: stable
```

### Search Functionality

The Material theme includes search by default. For enhanced search:

```yaml
plugins:
  - search:
      lang: en
      separator: '[\s\-\.]+'
```

## Sharing with Labmates

Once deployed, share the documentation:

1. **Direct Link**: Send the GitHub Pages URL
2. **Repository Access**: Add labmates as collaborators
3. **Local Access**: They can clone and run locally:

```bash
# Clone repository
git clone https://github.com/YOUR-USERNAME/doxorubicin-pipeline

# Install MkDocs
pip install mkdocs mkdocs-material

# Serve locally
cd doxorubicin-pipeline
mkdocs serve
```

## Monitoring Deployments

Check deployment status:
1. Go to repository → **Actions** tab
2. View workflow runs
3. Check deployment logs if issues occur

## Troubleshooting

### Build Fails

Check the Actions tab for error logs. Common issues:
- Missing Python dependencies
- Syntax errors in markdown
- Invalid mkdocs.yml configuration

### Page Not Updating

- Verify GitHub Pages is enabled
- Check if workflow completed successfully
- Clear browser cache (Ctrl+F5)
- Wait 5-10 minutes for CDN propagation

### 404 Errors

- Ensure `site_url` in mkdocs.yml matches your GitHub Pages URL
- Check file paths are correct (case-sensitive)
- Verify gh-pages branch exists and contains site files

## Best Practices

1. **Regular Updates**: Keep documentation synchronized with code
2. **Version Control**: Tag releases in documentation
3. **Review Process**: Have labmates review documentation PRs
4. **Broken Links**: Use link checker tools periodically
5. **Feedback**: Add feedback form or GitHub Issues link

## Resources

- [MkDocs Documentation](https://www.mkdocs.org/)
- [Material for MkDocs](https://squidfunk.github.io/mkdocs-material/)
- [GitHub Pages Documentation](https://docs.github.com/pages)
- [GitHub Actions for Pages](https://github.com/marketplace/actions/github-pages-action)
