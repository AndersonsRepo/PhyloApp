import itertools, os, subprocess, sys, math, dendropy, pprint, ast, uuid, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from randomcolor import RandomColor
from src import handler
import toytree, toyplot
from collections import ChainMap
from Bio import pairwise2, SeqIO
from Bio.pairwise2 import format_alignment


class InsufficientSequencesError(Exception):
    """Raised when a display/alignment is requested with <2 orthologs. Handled by
    main.py as a friendly message — deliberately NOT a bare ValueError so real
    ValueErrors from the collection pipeline still surface as genuine 500s."""


class PhyloTreeConstruction(object):

    def __init__(self, proteinAccession, proteinSeq,proteinDescription, GenomicContext, ParentDomains, Introns, ExonLenghts,
				 commonNames, GeneID, image_scaling, stretch):
        self.proteinAccessions = proteinAccession
        self.proteinSeqs = proteinSeq
        self.proteinDescs = proteinDescription
        self.GenomicContexts = GenomicContext
        self.parentDomains = ParentDomains
        self.Introns = Introns
        self.exonLengths = ExonLenghts
        self.commonNames = commonNames
        self.collectMultipleSequencingAlignment()
        self.rootedTreeConstruction()
        self.geneID = GeneID
        self.image_scaling = image_scaling
        self.stretch = stretch

    def rootedTreeConstruction(self):

        in_file = os.path.join('execs', 'tmp', 'aligned.tmp')
        out_file = os.path.join('execs', 'tmp', 'unrooted_tree.nwk')

        subprocess.run(["FastTree", "-out", out_file, in_file], check=True)

        rooted_tree = dendropy.Tree.get_from_path(out_file, schema='newick')
        # Midpoint rooting is degenerate for <3 taxa: dendropy collapses a 2-leaf tree to a
        # single leaf, which breaks every downstream leaf→accession mapping. Skip it for tiny trees.
        if len(rooted_tree.leaf_nodes()) >= 3:
            rooted_tree.reroot_at_midpoint()
        rooted_tree.write_to_path(os.path.join('execs', 'tmp', "rooted_tree.nwk"), schema='newick')

        newick_rooted_file = open(os.path.join('execs', 'tmp', "rooted_tree.nwk"), 'r')
        read_edit_newick = newick_rooted_file.read()

        # The tree generated sometimes has the [&R] region - if not stripped it will throw error. Try except handles if the [&R] is not generated
        try:

            stripped_tree = read_edit_newick.strip(r'\[&R\] ')
            with open(os.path.join('execs', 'tmp', "rooted_tree.nwk"), 'w') as writeStrippedTree:
                writeStrippedTree.write('')
                writeStrippedTree.write(stripped_tree)

                with open(os.path.join('execs', 'tmp', "rooted_tree.nwk"), 'w') as writeStrippedTree:
                    writeStrippedTree.write('')
                    writeStrippedTree.write(stripped_tree)

        except AttributeError:
            pass

    def collectMultipleSequencingAlignment(self):

        MSA = handler.MSAfileHandler()

        in_file = MSA.getUnalignedTmpPath()
        out_file = MSA.getAlignedTmpPath()

        MSA.clearPreviousInput(in_file)
        MSA.clearPreviousInput(out_file)

        protein_description = self.proteinDescs
        protein_sequence = self.proteinSeqs
        common_names = self.commonNames

        self.msa = []

        with open(in_file, 'a') as msaprotein_writeFile:

            for i in range(len(protein_description)):
                # Label MUST start with the accession: downstream getProteinAccession() (handler.py)
                # regex-extracts NP_/XP_ accessions FROM the tree leaf labels to re-index DB records.
                # Modern biopython no longer prefixes record.description with the accession, so prepend it.
                descLine = str('>'+self.proteinAccessions[i]+'_'+self.proteinDescs[i]+'_'+self.commonNames[i])
                protein = '\n'+ str(descLine.replace(' ','_')) + '\n' + str(protein_sequence[i])
                msaprotein_writeFile.write(protein)
                self.msa.append(str(protein_sequence[i]))

        # ponytail: clustalo exit-1 "1 sequence, nothing to align" surfaced as a raw 500.
        # An alignment/tree is meaningless with <2 taxa -> raise a clear message the route
        # turns into friendly UI text instead of an internal error.
        if len(self.msa) < 2:
            raise InsufficientSequencesError(
                "Select at least 2 orthologs — an alignment/tree needs 2+ sequences "
                "(you selected %d)." % len(self.msa))

        subprocess.run(
            ["clustalo", "-i", in_file, "-o", out_file, "--auto", "-v", "--force"],
            check=True,
        )

        self.MSA = SeqIO.parse(out_file, 'fasta')
        return self.MSA

    def constructTreeObj(self):

        tree = handler.treeOBjFileHandler()

        MSAfilePath = tree.getTreeInputPath()
        unrootedTreePath = tree.getTreeOutputPath()

        subprocess.run(["FastTree", "-out", MSAfilePath, unrootedTreePath], check=True)

        rootedTree = dendropy.Tree.get_from_path(unrootedTreePath, schema='newick')

        rootedTree.reroot_at_midpoint()

    def assignDomainColors(self, Domains):

        #Iterates through the domains taken from the database, removes the duplicates, and assigns a random color which will be used in the final figure
        rawDomainNames = [domain.keys() for domain in Domains]
        domainNames = []
        for domain in rawDomainNames:
            for eachDomain in domain:
                domainNames.append(eachDomain)

        domainNames = list(dict.fromkeys(domainNames))

        randomColor = RandomColor()
        domainNameColors = {domain:randomColor.generate()[0] for domain in domainNames}

        return domainNameColors

    def buildDomains(self):

        proteinAccessions = self.proteinAccessions
        parentDomains = self.parentDomains

        commonNames = {self.proteinAccessions[i]:self.commonNames[i] for i in range(len(self.commonNames))}
        proteinDescs = {self.proteinAccessions[i]:self.proteinDescs[i] for i in range(len(self.proteinDescs))}

        treeObj = handler.treeOBjFileHandler()
        treeObj.getRootedTreePath()

        with open(treeObj.getRootedTreePath()) as nwkTreeFile:
            nwkTree = nwkTreeFile.read()
            dt = dendropy.Tree.get(data=nwkTree, schema="newick", preserve_underscores=True)

        leafNames = [leaf.taxon.label for leaf in dt.leaf_node_iter()]

        accessionDomains = {proteinAccessions[i]: parentDomains[i] for i in range(len(leafNames))}

        domainColors = self.assignDomainColors(accessionDomains.values())

        domainMotifs = []

        # The leaf names contain the description so the accession must be stripped in order to index with protein accessions from db
        leafAccessionExtracted = treeObj.getProteinAccession([leaf for leaf in leafNames])

        for leaf in leafAccessionExtracted:

            domains = accessionDomains[leaf]
            domainLen = len(accessionDomains[leaf])

            domainName = [list(domains.keys())[i] for i in range(domainLen)]
            domainStart = [int(list(domains.values())[i].split(':')[0].strip('<').strip('>'))/self.image_scaling for i in range(domainLen)]
            domainEnd = [int(list(domains.values())[i].split(':')[1].strip('<').strip('>'))/self.image_scaling for i in range(domainLen)]

            domainColor = [domainColors[domain] for domain in domains]

            leafMotifs = []

            for i in range(domainLen):

                leafMotifs.append({'startLocation': int(domainStart[i]),
                                                'endLocation': int(domainEnd[i]),
                                                'shape': '<>',
                                                'width': None,
                                                'height': 12,
                                                'background': 'Black',
                                                'foreground': domainColor[i],
                                                'name':domainName[i]})


            domainMotifs.append({'domains':leafMotifs, 'name':leaf, 'commonNames':commonNames[leaf], 'proteinDescriptions':proteinDescs[leaf] })

        return {'Sequences':domainMotifs}

    def buildIntrons(self):

        proteinAccessions = self.proteinAccessions
        introns = self.Introns
        exonLengths = self.exonLengths
        commonNames = {self.proteinAccessions[i]:self.commonNames[i] for i in range(len(self.commonNames))}
        proteinDescs = {self.proteinAccessions[i]:self.proteinDescs[i] for i in range(len(self.proteinDescs))}



        treeObj = handler.treeOBjFileHandler()
        MSA = {treeObj.getProteinAccession(i.description): str(i.seq) for i in self.MSA}

        treeObj.getRootedTreePath()

        with open(treeObj.getRootedTreePath()) as nwkTreeFile:
            nwkTree = nwkTreeFile.read()
            t = dendropy.Tree.get(data=nwkTree, schema="newick", preserve_underscores=True)
            nwkTreeFile.close()

        leafNames = [leaf.taxon.label for leaf in t.leaf_node_iter()]

        accessionIntrons = {proteinAccessions[i]: [introns[i], exonLengths[i]] for i in range(len(leafNames))}

        dummyIntronMotif = [[0, 400, "-", None, 12, "Black", "Black", None]]
        intronMotifs = []

        #The leaf names contain the description so the accession must be stripped in order to index with protein accessions from db
        leafAccessionExtracted = treeObj.getProteinAccession([leaf for leaf in leafNames])
        lengths = []
        count = 1
        for leaf in leafAccessionExtracted:  # Corrects introns, and builds intron motifs


            intronPhases = accessionIntrons[leaf][0]
            exonLengths = accessionIntrons[leaf][1]


            if intronPhases and exonLengths != 'NONE':

                IPH = handler.ImageProcessingHandler()

                intronPhases = ast.literal_eval(intronPhases)
                exonLengths = ast.literal_eval(exonLengths)

                exonLength = [math.floor(int(str(exonLengths[i][0]).strip("'").split('-')[1]) / 3) for i in range(len(exonLengths))]
                lengths.append(exonLength)
                recordMotifs = []

                exonLocation, MSASeqlen = IPH.intron_fix(leaf, exonLength)


                for i in range(len(exonLocation)):

                    intronPhase = int(intronPhases[i]) % 3

                    if intronPhase == 0:
                        recordMotifs.append({'startLocation': exonLocation[i] - 1,
                                             'endLocation': exonLocation[i] + 1,
                                             'shape': '[]',
                                             'width': None,
                                             'height': 5,
                                             'background': 'Blue',
                                             'foreground': 'Blue',
                                             'realLocation': exonLocation[i]})

                    elif intronPhase == 1:
                        recordMotifs.append({'startLocation': exonLocation[i] - 1,
                                             'endLocation': exonLocation[i] + 1,
                                             'shape': '[]',
                                             'width': None,
                                             'height': 5,
                                             'background': 'Black',
                                             'foreground': 'Black',
                                             'realLocation': exonLocation[i]})


                    elif intronPhase == 2:
                        recordMotifs.append({'startLocation': exonLocation[i] - 1,
                                                           'endLocation': exonLocation[i] + 1,
                                                           'shape': '[]',
                                                           'width': None,
                                                           'height': 5,
                                                           'background': 'Grey',
                                                           'foreground': 'Grey',
                                                           'realLocation': exonLocation[i]})

                intronMotifs.append({'name':leaf, 'id':'000'+str(count),
                                     'introns':recordMotifs, 'len':MSASeqlen,
                                     'MSA':MSA[leaf], 'commonName':commonNames[leaf], 'proteinDescription':proteinDescs[leaf]})
                count +=1

        return {'Sequences':intronMotifs}

    def buildGenomicContext(self):

        #Set parent proteins and genomic context retrieved from SQLite into a variable
        proteinAccessions = self.proteinAccessions
        parentGC = self.GenomicContexts

        accessionGCdict = {proteinAccessions[i]:parentGC[i] for i in range(len(proteinAccessions))}

        #Largest length of the genomic context
        maxGClength = max([len(parentGC[i]) for i in range(len(parentGC))])


        #Strip all the domains from the entire datastructure so that all domains are stored in a single list
        #GCdomains = itertools.chain(*[[parentGC[i][j]['domain'] for j in range(len(parentGC[i]))] for i in range(len(proteinAccessions))])
        #GCdomains = list(itertools.chain(*GCdomains))
        #GCdomains = list(itertools.chain(*GCdomains))[::2]

        #Updated strip for all domains accounting for the conversion of list domain structure to more concise dictionary structure
        GCdomains = [[parentGC[i][j]['domain'] for j in range(len(parentGC[i]))] for i in range(len(proteinAccessions))][0]

        #ToDo: validate that this work around is making domains come out properly
        GCdomains = []
        for record in parentGC:
            for line in record:
                if line['domain'] != {}:
                    for item in list(line['domain'].keys()):
                        GCdomains.append(item)

        GCdomains = list(set(GCdomains))

        #ToDO: Figure out why this below code is restricting the domains in the list to raise KeyError below.
        #GCdomains = list(dict(ChainMap(*GCdomains)).keys())

        #Assign each domain a color, as key value pair (dict), which will be assigned during motif construction
        rand_color = RandomColor()
        GCcolors = {GCdomains[i]:rand_color.generate()[0] for i in range(len(GCdomains))}

        treeObj = handler.treeOBjFileHandler()
        treeObj.getRootedTreePath()

        with open(treeObj.getRootedTreePath()) as nwkTreeFile:
            nwkTree = nwkTreeFile.read()
            t = dendropy.Tree.get(data=nwkTree, schema="newick", preserve_underscores=True)
            nwkTreeFile.close()

        leafNames = [leaf.taxon.label for leaf in t.leaf_node_iter()]

        GCMotifs = {'Sequences':[]}

        # The leaf names contain the description so the accession must be stripped in order to index with protein accessions from db
        leafAccessionExtracted = treeObj.getProteinAccession([leaf for leaf in leafNames])

        geneIDs = {self.proteinAccessions[i]:self.geneID[i] for i in range(len(leafNames))}

        for j, leaf in enumerate(leafAccessionExtracted):

            try:
                # Function which takes the current leaf genomic context and aligns all working genes in same direction
                record = treeObj.fix_coding_direction(accessionGCdict[leaf], geneIDs[leaf])
                record = treeObj.fix_coding_alignment(record, geneIDs[leaf], maxGClength)

                coding_direction = [record[i]['coding_direction'] for i in range(len(record))]
                geneName = [record[i]['gene_name'] for i in range(len(record))]
                real_start = [record[i]['gene_start_seq'] for i in range(len(record))]
                real_end = [record[i]['gene_end_seq'] for i in range(len(record))]
                numberofDomains = [record[i]['domain'] for i in range(len(record))]

                seq = [record[i]['seq'] for i in range(len(record))]


                flip = [record[i]['flip'] for i in range(len(record))]

                numberofGenes = len([math.floor(record[i]['img_start']) for i in range(len(record))])
                start_gene_location = [math.floor(record[i]['img_start']-self.stretch) for i in range(len(record))]
                end_gene_location = [math.floor(record[i]['img_end']-self.stretch) for i in range(len(record))]

                recordMotifs = []

                for i in range(numberofGenes):

                    if i != None:

                        if coding_direction[i] == '-' and flip[i] == False:

                            if numberofDomains[i] != []:
                                recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                                   'artitraryendLocation': int(end_gene_location[i]),
                                                                    'startLocation':real_start[i],
                                                                    'endLocation': real_end[i],
                                                                    'length':abs(int(real_start[i])-int(real_end[i])),
                                                                   'shape': '[]',
                                                                   'width': None,
                                                                   'height': 12,
                                                                   'foreground': 'Black',
                                                                   'background': 'White',
                                                                   'direction': '<',
                                                                    'seq':seq[i],
                                                                   'geneName': geneName[i],
                                                                    'domains': [
                                                         {'start': numberofDomains[i][j].split(':')[0].replace('<', ''),
                                                          'color': GCcolors[j], 'name': j,
                                                          'end': numberofDomains[i][j].split(':')[1].replace('>', '')}

                                                         for j in numberofDomains[i]]})



                            else:
                                recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                     'artitraryendLocation': int(end_gene_location[i]),
                                                     'startLocation': real_start[i],
                                                     'endLocation': real_end[i],
                                                     'length': abs(int(real_start[i]) - int(real_end[i])),
                                                             'shape': '[]',
                                                             'width': None,
                                                             'height': 12,
                                                             'foreground': 'Black',
                                                             'background': 'White',
                                                                'direction': '<',
                                                             'geneName': geneName[i],
                                                                'seq': seq[i],
                                                             'domains': [{
                                                                             'size': None,
                                                                             'color': None,
                                                                             'name': None}]})

                        elif coding_direction[i] == '+' and flip[i] == True:

                            if numberofDomains[i] != []:
                                recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                     'artitraryendLocation': int(end_gene_location[i]),
                                                     'startLocation': real_start[i],
                                                     'endLocation': real_end[i],
                                                     'length': abs(int(real_start[i]) - int(real_end[i])),
                                                                   'shape': '[]',
                                                                   'width': None,
                                                                   'height': 12,
                                                                   'foreground': 'Black',
                                                                   'background': 'White',
                                                                   'direction': '<',
                                                                   'geneName': geneName[i],
                                                                    'seq': seq[i],
                                                                    'domains': [
                                                         {'start': numberofDomains[i][j].split(':')[0].replace('<', ''),
                                                          'color': GCcolors[j], 'name': j,
                                                          'end': numberofDomains[i][j].split(':')[1].replace('>', '')}

                                                         for j in numberofDomains[i]]})



                            else:
                                recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                     'artitraryendLocation': int(end_gene_location[i]),
                                                     'startLocation': real_start[i],
                                                     'endLocation': real_end[i],
                                                     'length': abs(int(real_start[i]) - int(real_end[i])),
                                                             'shape': '[]',
                                                             'width': None,
                                                             'height': 12,
                                                             'foreground': 'Black',
                                                             'background': 'White',
                                                            'direction': '<',
                                                             'geneName': geneName[i],
                                                            'seq': seq[i],
                                                             'domains': [{
                                                                             'size': None,
                                                                             'color': None,
                                                                             'name': None}]})

                        elif coding_direction[i] == '-' and flip[i] == True:

                            if numberofDomains[i] != []:
                                recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                     'artitraryendLocation': int(end_gene_location[i]),
                                                     'startLocation': real_start[i],
                                                     'endLocation': real_end[i],
                                                     'length': abs(int(real_start[i]) - int(real_end[i])),
                                                                   'shape': '[]',
                                                                   'width': None,
                                                                   'height': 12,
                                                                   'foreground': 'Black',
                                                                   'background': 'White',
                                                                   'direction': '>',
                                                                   'geneName': geneName[i],
                                                                    'seq': seq[i],
                                                                    'domains': [
                                                         {'start': numberofDomains[i][j].split(':')[0].replace('<', ''),
                                                          'color': GCcolors[j], 'name': j,
                                                          'end': numberofDomains[i][j].split(':')[1].replace('>', '')}

                                                         for j in numberofDomains[i]]})



                            else:
                                recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                     'artitraryendLocation': int(end_gene_location[i]),
                                                     'startLocation': real_start[i],
                                                     'endLocation': real_end[i],
                                                     'length': abs(int(real_start[i]) - int(real_end[i])),
                                                             'shape': '[]',
                                                             'width': None,
                                                             'height': 12,
                                                             'foreground': 'Black',
                                                             'background': 'White',
                                                            'direction': '>',
                                                             'geneName': geneName[i],
                                                                'seq': seq[i],
                                                             'domains': [{
                                                                             'size': None,
                                                                             'color': None,
                                                                             'name': None}]})

                        elif coding_direction[i] == '+' and flip[i] == False:

                                if numberofDomains[i] != []:

                                    recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                         'artitraryendLocation': int(end_gene_location[i]),
                                                         'startLocation': real_start[i],
                                                         'endLocation': real_end[i],
                                                         'length': abs(int(real_start[i]) - int(real_end[i])),
                                                                       'shape': '[]',
                                                                       'width': None,
                                                                       'height': 12,
                                                                       'foreground': 'Black',
                                                                       'background': 'White',
                                                                       'direction': '>',
                                                                       'geneName': geneName[i],
                                                                        'seq': seq[i],
                                                                        'domains': [
                                                             {'start': numberofDomains[i][j].split(':')[0].replace('<',''),
                                                              'color': GCcolors[j], 'name': j,
                                                              'end': numberofDomains[i][j].split(':')[1].replace('>',
                                                                                                                 '')}

                                                             for j in numberofDomains[i]]})




                                else:
                                    recordMotifs.append({'arbitrarystartLocation': int(start_gene_location[i]),
                                                         'artitraryendLocation': int(end_gene_location[i]),
                                                         'startLocation': real_start[i],
                                                         'endLocation': real_end[i],
                                                         'length': abs(int(real_start[i]) - int(real_end[i])),
                                                                       'shape': '[]',
                                                                       'width': None,
                                                                       'height': 12,
                                                                       'foreground': 'Black',
                                                                       'background': 'White',
                                                                       'direction': '>',
                                                                        'geneName': geneName[i],
                                                                        'seq': seq[i],
                                                                        'domains': [{
                                                                                       'size': None,
                                                                                       'color': None,
                                                                                       'name': None}]})
                    else:
                        recordMotifs.append(None)

                GCMotifs['Sequences'].append({'name':leaf, 'motifs':recordMotifs})

            except IndexError as e:
                print('Genomic Context IndexError at Sequence: %s, Error Traceback: %s' % (leaf, e))
            except TypeError:
                pass
            # except KeyError as e:
            #     print('Genomic Context KeyError at Sequence: %s, Error Traceback: %s' % (leaf, e))

        return GCMotifs

    def buildTree(self):

        treeObj = handler.treeOBjFileHandler()
        treeObj.getRootedTreePath()

        with open(treeObj.getRootedTreePath()) as nwkTreeFile:
            nwkTree = nwkTreeFile.read()


        if os.path.exists('static/images/tree_img.html'):
            os.remove('static/images/tree_img.html')
        rtre = toytree.tree(nwkTree)
        canvas, axes, mark = rtre.draw(width=400, height=300)
        toyplot.html.render(canvas, "static/images/tree_img.html")

def MSA(seq1, seq2, type='global'):
    '''

    :param seq1: Sequence #1 coming from front end structure that is aligning with the second sequence
    :param seq2: Sequence #2 coming from front end structure that is algining with the first sequence
    :return: multiple sequencing alignment object used to calculate the proximity
    '''

    if type == 'global':
        alignments = pairwise2.align.globalxx(seq1, seq2)
        product = format_alignment(*alignments[0])

        expression = r'=\d+'
        score = re.findall(expression, product)
        score = score[0].strip('=')

        return product

    if type == 'local':
        alignments = pairwise2.align.localxx(seq1, seq2)
        product = format_alignment(*alignments[0])

        expression = r'=\d+'
        score = re.findall(expression, product)
        score = score[0].strip('=')

        return score
