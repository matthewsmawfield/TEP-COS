#!/usr/bin/env node

const fs = require('fs');
const path = require('path');

/**
 * HTML to Markdown Converter for TEP-COS Site
 * Converts the built static HTML site into a clean markdown document
 */

class HTMLToMarkdownConverter {
    constructor() {
        this.output = '';
        this.currentSection = '';
    }

    decodeEntities(text) {
        const named = {
            amp: '&', lt: '<', gt: '>', quot: '"', apos: "'",
            nbsp: ' ', thinsp: ' ', ensp: ' ', emsp: ' ',
            mdash: '—', ndash: '–', minus: '−',
            lsquo: '‘', rsquo: '’', ldquo: '“', rdquo: '”',
            sbquo: '‚', bdquo: '„', hellip: '…', sect: '§', deg: '°',
            bull: '•', middot: '·', dagger: '†', Dagger: '‡', permil: '‰',
            plusmn: '±', times: '×', divide: '÷',
            ne: '≠', le: '≤', ge: '≥', sim: '∼', approx: '≈', asymp: '≈', equiv: '≡',
            prop: '∝', varpi: 'ϖ', gg: '≫', ll: '≪', gsim: '≳', lsim: '≲',
            infin: '∞', radic: '√', sup1: '¹', sup2: '²', sup3: '³',
            prime: '′', Prime: '″', sum: '∑', prod: '∏', part: '∂', nabla: '∇',
            int: '∫', forall: '∀', exist: '∃', empty: '∅', isin: '∈', notin: '∉',
            perp: '⊥', oplus: '⊕', otimes: '⊗', Box: '□',
            sup: '⊃', sub: '⊂', supe: '⊇', sube: '⊆', cap: '∩', cup: '∪',
            wedge: '∧', vee: '∨', odot: '⊙', sdot: '⋅', circ: '∘', ell: 'ℓ',
            hbar: 'ħ', micro: 'µ', pm: '±', oint: '∮', Oscr: '𝒪',
            rarr: '→', larr: '←', harr: '↔', rArr: '⇒', lArr: '⇐', hArr: '⇔',
            alpha: 'α', beta: 'β', gamma: 'γ', delta: 'δ', epsilon: 'ε', zeta: 'ζ',
            eta: 'η', theta: 'θ', iota: 'ι', kappa: 'κ', lambda: 'λ', mu: 'μ',
            nu: 'ν', xi: 'ξ', pi: 'π', rho: 'ρ', sigma: 'σ', tau: 'τ',
            upsilon: 'υ', phi: 'φ', chi: 'χ', psi: 'ψ', omega: 'ω',
            Gamma: 'Γ', Delta: 'Δ', Theta: 'Θ', Lambda: 'Λ', Xi: 'Ξ',
            Pi: 'Π', Sigma: 'Σ', Phi: 'Φ', Psi: 'Ψ', Omega: 'Ω',
            vartheta: 'ϑ', thetasym: 'ϑ', varphi: 'ϕ',
            aacute: 'á', Aacute: 'Á', agrave: 'à', Agrave: 'À', acirc: 'â', Acirc: 'Â', auml: 'ä', Auml: 'Ä', atilde: 'ã', Atilde: 'Ã', aring: 'å', Aring: 'Å',
            eacute: 'é', Eacute: 'É', egrave: 'è', Egrave: 'È', ecirc: 'ê', Ecirc: 'Ê', euml: 'ë', Euml: 'Ë',
            iacute: 'í', Iacute: 'Í', igrave: 'ì', Igrave: 'Ì', icirc: 'î', Icirc: 'Î', iuml: 'ï', Iuml: 'Ï',
            oacute: 'ó', Oacute: 'Ó', ograve: 'ò', Ograve: 'Ò', ocirc: 'ô', Ocirc: 'Ô', ouml: 'ö', Ouml: 'Ö', otilde: 'õ', Otilde: 'Õ',
            uacute: 'ú', Uacute: 'Ú', ugrave: 'ù', Ugrave: 'Ù', ucirc: 'û', Ucirc: 'Û', uuml: 'ü', Uuml: 'Ü',
            yacute: 'ý', Yacute: 'Ý', yuml: 'ÿ',
            ccedil: 'ç', Ccedil: 'Ç', ntilde: 'ñ', Ntilde: 'Ñ', nacute: 'ń', Nacute: 'Ń',
            scaron: 'š', Scaron: 'Š', ccaron: 'č', Ccaron: 'Č', rcaron: 'ř', Rcaron: 'Ř', zcaron: 'ž', Zcaron: 'Ž',
            oslash: 'ø', Oslash: 'Ø', aelig: 'æ', AElig: 'Æ', szlig: 'ß',
            check: '✔', cross: '✘'
        };
        return text
            .replace(/&([a-zA-Z]+);/g, (match, name) => named[name] !== undefined ? named[name] : match)
            .replace(/&#(\d+);/g, (match, num) => {
                try { return String.fromCodePoint(Number(num)); } catch(e) { return match; }
            })
            .replace(/&#x([0-9a-fA-F]+);/g, (match, hex) => {
                try { return String.fromCodePoint(parseInt(hex, 16)); } catch(e) { return match; }
            });
    }

    /**
     * Convert HTML string to markdown with proper academic formatting
     */
    htmlToMarkdown(html) {
        // Remove script tags and their content
        html = html.replace(/<script\b[^<]*(?:(?!<\/script>)<[^<]*)*<\/script>/gi, '');
        
        // Remove style tags and their content
        html = html.replace(/<style\b[^<]*(?:(?!<\/style>)<[^<]*)*<\/style>/gi, '');
        
        // Remove comments
        html = html.replace(/<!--[\s\S]*?-->/g, '');

        // Convert \begin{equation}...\end{equation} to $$...$$ preserving \label
        html = html.replace(/\\begin\{equation\}([\s\S]*?)\\end\{equation\}/g, (match, body) => `\n\n$$\n${body.trim()}\n$$\n\n`);

        // Convert tables early (before <br> conversion and paragraph collapsing)
        html = html.replace(/<table[^>]*>([\s\S]*?)<\/table>/gi, (match) => this.convertTable(match));
        
        // Preserve MathJax expressions before processing
        const mathExpressions = [];
        html = html.replace(/<span[^>]*class=["'][^"']*MathJax[^"']*["'][^>]*>.*?<\/span>/gi, (match) => {
            mathExpressions.push(match);
            return `__MATH_EXPRESSION_${mathExpressions.length - 1}__`;
        });
        
        // Convert manuscript sections to proper markdown structure FIRST
        html = html.replace(/<div[^>]*class=["'][^"']*manuscript-section[^"']*["'][^>]*data-section=["']([^"']*)["'][^>]*>/gi, '\n\n## $1\n\n');
        
        // Convert headers
        html = html.replace(/<h1[^>]*>([\s\S]*?)<\/h1>/gi, '\n# $1\n\n');
        html = html.replace(/<h2[^>]*>([\s\S]*?)<\/h2>/gi, '\n## $1\n\n');
        html = html.replace(/<h3[^>]*>([\s\S]*?)<\/h3>/gi, '\n### $1\n\n');
        html = html.replace(/<h4[^>]*>([\s\S]*?)<\/h4>/gi, '\n#### $1\n\n');
        html = html.replace(/<h5[^>]*>([\s\S]*?)<\/h5>/gi, '\n##### $1\n\n');
        html = html.replace(/<h6[^>]*>([\s\S]*?)<\/h6>/gi, '\n###### $1\n\n');
        
        // Convert paragraphs (collapse internal whitespace to avoid markdown code-block indentation)
        html = html.replace(/<p\b[^>]*>(.*?)<\/p>/gis, (match, inner) => {
            const cleaned = inner.replace(/\s+/g, ' ').trim();
            return `${cleaned}\n\n`;
        });

        // Convert strong/bold (avoid mid-sentence bold in generated markdown)
        html = html.replace(/<(strong|b)[^>]*>(.*?)<\/(strong|b)>/gis, '$2');
        
        // Convert images
        html = html.replace(/<img[^>]*src=["']([^"']*)["'][^>]*alt=["']([^"']*)["'][^>]*>/gi, (match, src, alt) => {
            // Fix path for root-level markdown
            if (src.startsWith('figures/')) {
                src = 'site/' + src;
            }
            return `\n![${alt}](${src})\n`;
        });
        
        // Convert emphasis/italic
        html = html.replace(/<(em|i)[^>]*>(.*?)<\/(em|i)>/gi, '*$2*');

        // Convert links
        html = html.replace(/<a[^>]*href=["']([^"']*)["'][^>]*>(.*?)<\/a>/gi, '[$2]($1)');
        
        // Convert lists
        html = html.replace(/<ul[^>]*>/gi, '\n');
        html = html.replace(/<\/ul>/gi, '\n');
        html = html.replace(/<ol[^>]*>/gi, '\n');
        html = html.replace(/<\/ol>/gi, '\n');
        html = html.replace(/<li[^>]*>([\s\S]*?)<\/li>/gi, (match, inner) => {
            const cleaned = inner.replace(/\s+/g, ' ').trim();
            return `- ${cleaned}\n`;
        });
        
        // Convert blockquotes
        html = html.replace(/<blockquote[^>]*>(.*?)<\/blockquote>/gi, '\n> $1\n\n');
        
        // Convert code blocks
        const codeBlocks = [];
        html = html.replace(/<pre[^>]*>\s*<code[^>]*>([\s\S]*?)<\/code>\s*<\/pre>/gi, (match, code) => {
            codeBlocks.push(code);
            return `\n\n@@@CODEBLOCK_${codeBlocks.length - 1}@@@\n\n`;
        });
        html = html.replace(/<pre[^>]*>([\s\S]*?)<\/pre>/gi, (match, code) => {
            codeBlocks.push(code);
            return `\n\n@@@CODEBLOCK_${codeBlocks.length - 1}@@@\n\n`;
        });
        html = html.replace(/<code[^>]*>(.*?)<\/code>/gi, '`$1`');
        
        // Convert line breaks
        html = html.replace(/<br\s*\/?>/gi, '\n');
        
        // Convert horizontal rules
        html = html.replace(/<hr\s*\/?>/gi, '\n---\n\n');
        
        // Convert divs with special classes to markdown equivalents
        html = html.replace(/<div[^>]*class=["'][^"']*abstract[^"']*["'][^>]*>/gi, '');
        html = html.replace(/<div[^>]*class=["'][^"']*theorem[^"']*["'][^>]*>/gi, '\n**Theorem:**\n');
        html = html.replace(/<div[^>]*class=["'][^"']*principle[^"']*["'][^>]*>/gi, '\n');
        html = html.replace(/<div[^>]*class=["'][^"']*proof[^"']*["'][^>]*>/gi, '\n*Proof:*\n');
        html = html.replace(/<div[^>]*class=["'][^"']*experimental-section[^"']*["'][^>]*>/gi, '\n**Experimental Section:**\n');
        html = html.replace(/<div[^>]*class=["'][^"']*critical-analysis[^"']*["'][^>]*>/gi, '\n**Critical Analysis:**\n');
        html = html.replace(/<div[^>]*class=["'][^"']*significance[^"']*["'][^>]*>/gi, '\n**Significance:**\n');
        html = html.replace(/<div[^>]*class=["'][^"']*key-finding[^"']*["'][^>]*>/gi, '\n**Key Finding:**\n');
        html = html.replace(/<div[^>]*class=["'][^"']*validation-box[^"']*["'][^>]*>/gi, '\n**Validation:**\n');
        
        // Handle abstract section specially
        html = html.replace(/## Abstract\s*\n\s*<h2>Abstract<\/h2>/gi, '## Abstract\n\n');

        html = html.replace(/<(?!\/?[a-zA-Z!])/g, '&lt;');

        // Preserve sub/sup tags before generic stripping
        const subTags = [];
        html = html.replace(/<sub>(.*?)<\/sub>/gi, (match, inner) => {
            subTags.push(inner);
            return `__SUB_${subTags.length - 1}__`;
        });
        const supTags = [];
        html = html.replace(/<sup>(.*?)<\/sup>/gi, (match, inner) => {
            supTags.push(inner);
            return `__SUP_${supTags.length - 1}__`;
        });

        // Remove remaining HTML tags
        html = html.replace(/<[^>]+>/g, '');
        
        // Restore MathJax expressions
        mathExpressions.forEach((expr, index) => {
            html = html.replace(`__MATH_EXPRESSION_${index}__`, () => expr);
        });
        
        // Restore sub/sup tags
        subTags.forEach((inner, index) => {
            html = html.replace(`__SUB_${index}__`, () => `<sub>${inner}</sub>`);
        });
        supTags.forEach((inner, index) => {
            html = html.replace(`__SUP_${index}__`, () => `<sup>${inner}</sup>`);
        });
        
        // Decode HTML entities completely
        html = this.decodeEntities(html);

        // Remove leading indentation on every line (prevents accidental markdown code blocks)
        html = html.replace(/^[ \t]+/gm, '');
        
        // Clean up whitespace
        html = html.replace(/\n\s*\n\s*\n/g, '\n\n');
        html = html.replace(/^\s+|\s+$/g, '');

        // Restore fenced code blocks after generic tag and whitespace cleanup
        codeBlocks.forEach((code, index) => {
            const decodedCode = code
                .replace(/&amp;/g, '&')
                .replace(/&lt;/g, '<')
                .replace(/&gt;/g, '>')
                .replace(/&quot;/g, '"')
                .replace(/&#39;/g, "'")
                .replace(/&nbsp;/g, ' ')
                .replace(/^\n+|\n+$/g, '');
            html = html.replace(`@@@CODEBLOCK_${index}@@@`, () => `\n\n\`\`\`\n${decodedCode}\n\`\`\`\n\n`);
        });
        
        // Remove duplicate headers (same header appearing consecutively)
        html = html.replace(/(##\s+[^\n]+)\n+\1/g, '$1');
        
        // Clean up any remaining formatting issues
        html = html.replace(/\n{3,}/g, '\n\n');
        
        return html;
    }

    /**
     * Convert HTML table to markdown table
     */
    convertTable(tableHtml) {
        const rows = [];
        const rowMatches = tableHtml.match(/<tr[^>]*>([\s\S]*?)<\/tr>/gi);
        
        if (!rowMatches) return '';
        
        rowMatches.forEach((row) => {
            const cells = row.match(/<t[dh][^>]*>([\s\S]*?)<\/t[dh]>/gi);
            if (cells) {
                const cellTexts = cells.map(cell => {
                    let text = cell
                        .replace(/<br\s*\/?>/gi, ' ')
                        .replace(/<(strong|b)[^>]*>([\s\S]*?)<\/(strong|b)>/gi, '$2')
                        .replace(/<(em|i)[^>]*>([\s\S]*?)<\/(em|i)>/gi, '*$2*')
                        .replace(/<code[^>]*>([\s\S]*?)<\/code>/gi, '`$1`')
                        .replace(/<a[^>]*href=["']([^"']*)["'][^>]*>([\s\S]*?)<\/a>/gi, '[$2]($1)');
                    text = text.replace(/<sup>([^<]*)<\/sup>/gi, (m, p1) => {
                        const superMap = {'0':'⁰','1':'¹','2':'²','3':'³','4':'⁴','5':'⁵','6':'⁶','7':'⁷','8':'⁸','9':'⁹','-':'⁻','+':'⁺','−':'⁻'};
                        return p1.split('').map(c => superMap[c] || c).join('');
                    });
                    text = text.replace(/<sub>([^<]*)<\/sub>/gi, (m, p1) => {
                        const subMap = {'0':'₀','1':'₁','2':'₂','3':'₃','4':'₄','5':'₅','6':'₆','7':'₇','8':'₈','9':'₉','-':'₋','+':'₊'};
                        return p1.split('').map(c => subMap[c] || c).join('');
                    });
                    text = text.replace(/<sub[^>]*>([\s\S]*?)<\/sub>/gi, '<sub>$1</sub>');
                    text = text.replace(/<sup[^>]*>([\s\S]*?)<\/sup>/gi, '<sup>$1</sup>');
                    text = text.replace(/<\/?[a-zA-Z][^>]*>/g, function(m) {
                        const tag = m.replace(/[<\/>]/g, '').split(/\s/)[0].toLowerCase();
                        return (tag === 'sub' || tag === 'sup') ? m : '';
                    });
                    text = this.decodeEntities(text).replace(/\s+/g, ' ').trim();
                    // Replace bare | inside $...$ with \vert and escape remaining | outside $...$
                    let out = '';
                    let idx = 0;
                    const mathRe = /\$([^$]+)\$/g;
                    let mm;
                    while ((mm = mathRe.exec(text)) !== null) {
                        out += text.slice(idx, mm.index).replace(/\|/g, '\\|');
                        out += '$' + mm[1].replace(/\|/g, '\\vert ') + '$';
                        idx = mm.index + mm[0].length;
                    }
                    out += text.slice(idx).replace(/\|/g, '\\|');
                    return out;
                });
                rows.push(cellTexts);
            }
        });
        
        if (rows.length === 0) return '';
        
        const width = rows[0].length;
        const padRow = (r) => Array.from({ length: width }, (_, i) => r[i] !== undefined ? r[i] : '');
        let markdown = '\n\n';
        rows.forEach((row, index) => {
            const padded = padRow(row);
            markdown += '| ' + padded.join(' | ') + ' |\n';
            if (index === 0) {
                markdown += '| ' + padded.map(() => '---').join(' | ') + ' |\n';
            }
        });
        markdown += '\n';
        
        return markdown;
    }

    /**
     * Extract title and metadata from HTML
     */
    extractMetadata(html) {
        const titleMatch = html.match(/<title[^>]*>(.*?)<\/title>/i);
        const title = titleMatch ? titleMatch[1] : 'What Do Precision Tests of General Relativity Actually Measure?';
        
        const authorMatch = html.match(/<meta[^>]*name=["']author["'][^>]*content=["']([^"']*)["']/i);
        const author = authorMatch ? authorMatch[1] : 'Matthew Lukin Smawfield';
        
        const versionMatch = html.match(/<div[^>]*class=["'][^"']*version[^"']*["'][^>]*>(.*?)<\/div>/i);
        const version = versionMatch ? versionMatch[1]
            .replace(/<[^>]+>/g, '')
            .replace(/^Version:\s*/i, '')
            .trim() : 'v0.12 (Caracas)';
        
        const dateMatch = html.match(/<div[^>]*class=["'][^"']*date[^"']*["'][^>]*>(.*?)<\/div>/i);
        const date = dateMatch ? dateMatch[1].replace(/<[^>]+>/g, '').trim() : 'First published: 31 December 2025';
        
        // Robust DOI extraction (handles links and plain text, matches across newlines)
        const doiDivMatch = html.match(/<div[^>]*class=["'][^"']*doi[^"']*["'][^>]*>([\s\S]*?)<\/div>/i);
        let doi = '[DOI]';
        if (doiDivMatch) {
            // Remove comments and tags to get raw text
            let rawDoi = doiDivMatch[1].replace(/<!--[\s\S]*?-->/g, '').replace(/<[^>]+>/g, '').trim();
            // Remove "DOI:" prefix if present
            doi = rawDoi.replace(/^DOI:\s*/i, '');
        }
        
        return { title, author, version, date, doi };
    }

    /**
     * Extract main content from HTML
     */
    extractMainContent(html) {
        // Find the manuscript-content div and extract only its contents (exclude navigation)
        const startMatch = html.match(/<div[^>]*id=["']manuscript-content["'][^>]*>/i);
        if (!startMatch) {
            throw new Error('Could not find manuscript-content div');
        }
        
        const startIndex = startMatch.index + startMatch[0].length;

        // Prefer to stop before the manuscript navigation component, if present
        const remainder = html.substring(startIndex);
        const navMatch = remainder.match(/<nav[^>]*class=["'][^"']*manuscript-nav[^"']*["'][^>]*>/i);

        let endIndex;
        if (navMatch) {
            endIndex = startIndex + navMatch.index;
        } else {
            // Fallback: stop at the closing main tag
            const endMatch = html.match(/<\/main>/i);
            if (!endMatch) {
                throw new Error('Could not find closing main tag');
            }
            endIndex = endMatch.index;
        }
        
        // Extract the content between these points
        const content = html.substring(startIndex, endIndex);
        
        return content;
    }

    /**
     * Convert the built HTML site to markdown
     */
    async convertSiteToMarkdown() {
        console.log('🔄 Converting HTML site to markdown...');
        
        try {
            // Read the built HTML file
            const htmlPath = path.join(__dirname, 'dist', 'index.html');
            if (!fs.existsSync(htmlPath)) {
                throw new Error('Built HTML file not found. Please run "npm run build" first.');
            }
            
            const html = fs.readFileSync(htmlPath, 'utf8');
            
            // Extract metadata
            const metadata = this.extractMetadata(html);
            
            // Extract main content
            const mainContent = this.extractMainContent(html);
            
            // Convert to markdown
            const markdownContent = this.htmlToMarkdown(mainContent);
            
            // Build the complete markdown document
            const markdown = this.buildMarkdownDocument(metadata, markdownContent);
            
            // Write to file with versioned filename
            const versionSlug = metadata.version.replace(/[()]/g, '').replace(/\s+/g, '-');
            const outputPath = path.join(__dirname, '..', `E10-TEP-COS-${versionSlug}.md`);
            fs.writeFileSync(outputPath, markdown, 'utf8');

            // Keep the shared collection archive (../manuscripts/) in sync
            try {
                const sharedArchiveDir = path.join(__dirname, '..', '..', 'manuscripts');
                if (fs.existsSync(sharedArchiveDir)) {
                    const archiveName = path.basename(outputPath);
                    const paperPrefix = archiveName.split('-')[0];
                    for (const staleFile of fs.readdirSync(sharedArchiveDir)) {
                        if (staleFile !== archiveName && staleFile.endsWith('.md') && staleFile.startsWith(`${paperPrefix}-TEP`)) {
                            fs.rmSync(path.join(sharedArchiveDir, staleFile));
                        }
                    }
                    fs.copyFileSync(outputPath, path.join(sharedArchiveDir, archiveName));
                    console.log(`📄 Copied to shared archive: manuscripts/${archiveName}`);
                }
            } catch (archiveError) {
                console.warn(`⚠️  Could not update shared manuscripts archive: ${archiveError.message}`);
            }
            
            console.log('✅ Markdown conversion complete!');
            console.log(`📄 Output: ${outputPath}`);
            console.log(`📊 Document: ${metadata.title}`);
            console.log(`👤 Author: ${metadata.author}`);
            console.log(`📅 Version: ${metadata.version}`);
            
            return outputPath;
            
        } catch (error) {
            console.error('❌ Markdown conversion failed:', error.message);
            process.exit(1);
        }
    }

    /**
     * Build the complete markdown document with metadata
     */
    buildMarkdownDocument(metadata, content) {
        // Clean up the title to remove the author part
        const cleanTitle = metadata.title.replace(' | Matthew Lukin Smawfield', '');
        const dateParts = metadata.date
            .replace(/^First published:\s*/i, '')
            .split(/\s*[·|]\s*/);
        const originalDate = dateParts[0].trim();
        const timestamp = (dateParts[1] || '30 September 2026')
            .replace(/^(?:Last updated|Updated):\s*/i, '')
            .trim();
        
        return `# ${cleanTitle}
**${metadata.author}**
Version: ${metadata.version}
First published: ${originalDate} · Last updated: ${timestamp}
DOI: ${metadata.doi}

---

${content}

---

*This document was automatically generated from the TEP-COS research site. For the interactive version with figures and enhanced formatting, visit: https://mlsmawfield.com/tep/cos/*

*Related Work:*
- [TEP Theory](https://doi.org/10.5281/zenodo.16921911) (Foundational framework)
- [TEP-GNSS I](https://doi.org/10.5281/zenodo.17127229) (Multi-Center Analysis)
- [TEP-GNSS II](https://doi.org/10.5281/zenodo.17517141) (25-Year Analysis)
- [TEP-GNSS III](https://doi.org/10.5281/zenodo.17860166) (Raw RINEX Validation)

*Source code available at: https://github.com/matthewsmawfield/TEP-COS*
`;
    }
}

// Main execution
async function main() {
    const converter = new HTMLToMarkdownConverter();
    await converter.convertSiteToMarkdown();
}

// Run if called directly
if (require.main === module) {
    main();
}

module.exports = { HTMLToMarkdownConverter };
