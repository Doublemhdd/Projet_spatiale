%% INSEA. Adaptation de la classe insea.cls du PFA au cas d'étude en quatre pages.
%% Le corps report, les deux logos, les couleurs et les courbes du PFA sont conservés.
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{insea}[2026/12/24 INSEA - étude en quatre pages]
\DeclareOption*{\PassOptionsToClass{\CurrentOption}{report}}
\ProcessOptions\relax
\LoadClass[a4paper,12pt,twoside]{report}
\RequirePackage[T1]{fontenc}
\RequirePackage[utf8]{inputenc}
\RequirePackage{lmodern,textcomp}
\RequirePackage[table]{xcolor}
\RequirePackage{graphicx,amsmath,amssymb,icomma}
\RequirePackage{tikz}
\usetikzlibrary{calc,backgrounds}
\RequirePackage{array,tabularx,booktabs}
\RequirePackage{geometry,microtype,fancyhdr,titlesec}
\RequirePackage{hyperref}
\geometry{left=18.8mm,right=18.8mm,top=21mm,bottom=19mm,headheight=17pt,headsep=11pt,footskip=25pt}
% Nuancier du modèle d'origine.
\definecolor{dg}{HTML}{018754}
\definecolor{lg}{HTML}{79B695}
\definecolor{wg}{HTML}{C4DCCE}
\definecolor{vert}{HTML}{006B47}
\definecolor{encre}{HTML}{142D2E}
\definecolor{gris}{HTML}{3F5557}
\definecolor{trait}{HTML}{BFD5CB}
\definecolor{sauge}{HTML}{EEF6F1}
\tikzset{background rectangle/.style={thin,draw=lg,fill=wg,rounded corners=1ex}}
\newcommand{\@supervisor}{}
\newcommand{\supervisor}[1]{\renewcommand{\@supervisor}{#1}}
\newcommand{\sousTitre}[1]{\def\@sousTitre{#1}}
\newcommand{\module}[1]{\def\@module{#1}}
\newcommand{\groupe}[1]{\def\@groupe{#1}}
\renewcommand{\and}{\\}
\renewcommand\thesection{\arabic{section}}
\renewcommand\thesubsection{\thesection.\arabic{subsection}}
\renewcommand{\contentsname}{Sommaire}
\renewcommand{\figurename}{Figure}
\renewcommand{\tablename}{Tableau}
\renewcommand{\bibname}{Références}
\setcounter{secnumdepth}{2}
\titleformat{\section}{\Large\bfseries\color{encre}}{\color{dg}\thesection}{.65em}{}
\titleformat{\subsection}{\large\bfseries\color{encre}}{\thesubsection}{.65em}{}
\titlespacing*{\section}{0pt}{1.45ex}{.65ex}
\titlespacing*{\subsection}{0pt}{.95ex}{.45ex}
\setlength{\parindent}{0pt}
\setlength{\parskip}{4pt}
\setlength{\emergencystretch}{2em}
\hyphenpenalty=10000
\raggedbottom
\pagestyle{fancy}
\fancyhf{}
\fancyhead[LE,RO]{\small\slshape\nouppercase{\leftmark}}
\fancyhead[LO,RE]{\small\scshape\textcolor{vert}{INSEA}\enspace\textcolor{lg}{/}\enspace Économétrie spatiale}
\fancyfoot[L]{\footnotesize\color{gris}\@groupe\enspace / \enspace Maroc, 2001--2025}
\fancyfoot[R]{\thepage}
\renewcommand{\headrulewidth}{0.5pt}
\renewcommand{\footrulewidth}{0pt}
\fancypagestyle{frontpage}{\fancyhf{}\renewcommand{\headrulewidth}{0pt}\renewcommand{\footrulewidth}{0pt}}
% Courbes de la page de garde du PFA. Échelle adaptée pour conserver le résumé.
\newcommand{\motifINSEA}{%
\begin{tikzpicture}[remember picture,overlay]
 \begin{scope}[shift={(current page.north west)},scale=.24,draw=dg,line width=.43pt]
  \foreach \a in {6.5,7,...,10} {
   \draw (\a,0) .. controls ({\a-.25},-4) and (1,-5) .. (0,{-\a-2});
  }
 \end{scope}
 \begin{scope}[shift={(current page.south east)},scale=.26,draw=dg,line width=.43pt]
  \path[fill=dg] (-6,0) .. controls (-5.75,4) and (-1,5) .. (0,8) -- (0,0) -- cycle;
  \foreach \a in {6.5,7,...,10} {
   \draw (-\a,0) .. controls ({-\a+.25},4) and (-1,5) .. (0,{\a+2});
  }
 \end{scope}
\end{tikzpicture}}
\renewcommand{\maketitle}{%
\thispagestyle{frontpage}%
\begingroup
\setlength{\parskip}{0pt}%
\vspace*{-27pt}
\noindent\makebox[0pt][l]{\motifINSEA}%
\hspace*{12pt}\begin{minipage}[c]{.158\linewidth}\centering
  \includegraphics[width=64pt]{Images/hcp.png}
\end{minipage}\hfill
\begin{minipage}[c]{.618\linewidth}\centering
  {\fontsize{10.2}{11.6}\selectfont\scshape Royaume du Maroc\\Haut-Commissariat au Plan\\
  Institut National de Statistique\\et d'Économie Appliquée\par}
  \vspace{2.4pt}
  {\fontsize{19}{20}\selectfont\color{lg}INSEA\par}
\end{minipage}\hfill
\begin{minipage}[c]{.158\linewidth}\centering
  \includegraphics[height=55pt]{Images/logo.png}
\end{minipage}\hspace*{12pt}\par
\vspace{14pt}
{\centering
\begin{tikzpicture}[show background rectangle]
 \node[align=center,text width=.907\linewidth,inner xsep=10pt,inner ysep=10pt] (theme) {%
   {\fontsize{16.1}{18.5}\selectfont\scshape\color{vert}\@title\par}
   \vspace{3.0pt}
   {\fontsize{10.55}{12}\selectfont\itshape\color{encre}\@sousTitre\par}};
 \node[fill=lg,draw=dg,rounded corners=.3ex,anchor=west,inner xsep=7pt,inner ysep=2pt] at ([xshift=12pt]theme.north west) {\color{white}\itshape Sujet};
\end{tikzpicture}\par}
\vspace{8pt}
\noindent\hspace*{14pt}\begin{minipage}[t]{.55\linewidth}\raggedright
 {\small\bfseries\color{vert}Réalisé par\par}\vspace{3pt}
 {\fontsize{10.15}{12.35}\selectfont\@author\par}
\end{minipage}\hfill
\begin{minipage}[t]{.343\linewidth}\raggedright
 {\small\bfseries\color{vert}Encadré par\par}\vspace{3pt}
 {\fontsize{10.4}{12.7}\selectfont\@supervisor\par}
 \vspace{5pt}
 {\small\bfseries\color{vert}\@module\par}
 {\fontsize{10.15}{12.35}\selectfont\@groupe\enspace/\enspace 2026--2027\\Rabat, le \@date\par}
\end{minipage}\hspace*{6pt}\par
\vspace{8pt}{\color{lg}\hrule height .6pt}
\endgroup}
\endinput
