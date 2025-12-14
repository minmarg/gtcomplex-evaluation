#!/usr/bin/env python3

import datetime
import sys, os, io
import tarfile, gzip
import numpy as np
from Bio import PDB
from Bio.PDB import PDBParser, MMCIFParser, PDBIO
from Bio.PDB.mmcifio import MMCIFIO
from optparse import OptionParser

class MyException(Exception):
    pass

description = ("Extract first models from structure files")

def get_archive_file(option, opt, value, parser):
    setattr(parser.values, option.dest, value.rsplit(':',1))

def get_list(option, opt, value, parser):
    setattr(parser.values, option.dest, value.split(','))

def ParseArguments():
    """Parse command-line options.
    """
    parser = OptionParser(description=description)

    parser.add_option("-i", "--file", type=str,
              action='callback', callback=get_archive_file, dest='file',
              help="Optionally gzipped, structure file (.pdb, .cif) or " \
                ".tar archive containing structure files", metavar="FILE")
    parser.add_option("-m", "--model", dest="mod", type=int, default=-999999,
              help="Structure's model number (optional)", metavar="NUMBER")
    parser.add_option("-o", "--outfile", dest="output",
              help="Output file in mmCIF format", metavar="FILE")

    (options, args) = parser.parse_args()

    if not (options.file[0] and os.path.isfile(options.file[0])):
        sys.stderr.write("E: Input file not found: " + options.file[0] + "\n")
        sys.exit(1)

    if not options.output:
        sys.stderr.write("E: Output file is not provided.\n")
        sys.exit(1)

    return options



def GetStructure(tfo, filename, extn, filestring):
    """read a structure from filehandle
    """
    erc = 1; structure = None
    try:
        if tfo is not None:
            try:
                with tfo.extractfile(filename) as tfefh:
                    tfefh = gzip.open(tfefh,'rt') if extn == '.gz' else io.TextIOWrapper(tfefh)
                    structure = PDBParser().get_structure('?', tfefh)
                    if len([_ for _ in structure.get_chains()]) < 1: raise ValueError
            except:# Exception as e:
                #print(e)
                with tfo.extractfile(filename) as tfefh:
                    tfefh = gzip.open(tfefh,'rt') if extn == '.gz' else io.TextIOWrapper(tfefh)
                    structure = MMCIFParser().get_structure('?', tfefh)
                    tfefh.seek(0)
        else:
            try:
                fo = gzip.open(filename,'rt') if extn == '.gz' else open(filename)
                structure = PDBParser().get_structure('?', fo)
                if len([_ for _ in structure.get_chains()]) < 1:
                    fo.close()
                    raise ValueError
            except:
                fo = gzip.open(filename,'rt') if extn == '.gz' else open(filename)
                structure = MMCIFParser().get_structure('?', fo)
                fo.seek(0)
            finally:
                fo.close()
    except Exception as e:
        #print(e)
        sys.stderr.write("E: File ignored: " + filestring + '\n')
        erc = 0
    return [erc, structure]


def GetStructureModel(fnamelst, modelnum):
    """
    read a structure file and extract the required model from it
    """
    basename = os.path.basename(fnamelst[0])
    dirname = os.path.dirname(fnamelst[0])
    name, extension = os.path.splitext(basename)
    erc = 1; model = None

    try:
        if extension == '.tar':
            if len(fnamelst) < 2:
                raise MyException('E: Member not specified (should follow :) for .tar archive ' + fnamelst[0])
            with tarfile.open(fnamelst[0],'r') as tfo:
                tfentry = tfo.getmember(fnamelst[1])
                tfentn = tfentry.name
                tfebname, tfeextn0 = os.path.splitext(os.path.basename(tfentn))
                tfebnam2, tfeextn1 = os.path.splitext(os.path.basename(tfebname))
                code, structure = GetStructure(tfo, tfentry, tfeextn0, fnamelst[0] + ':' + tfentn)

        else:
            code, structure = GetStructure(None, fnamelst[0], extension, fnamelst[0])

        if not code: raise MyException('E: Reading structure failed.')

        if modelnum > -99999:
            for mod in structure.get_models():
                if mod.serial_num == modelnum: model = mod; break
        if model is None:
            model = structure.get_list()[0] #1st model

        if model is None: raise MyException('E: Model unidentified: ' + fnamelst[0])

        model = model.copy()

    except Exception as e:
        ##if hasattr(e,'message'):
        sys.stderr.write(str(e) + '\n')
        erc = 0

    return [erc, model]



if __name__ == "__main__":
    options = ParseArguments()

    code = 1

    code, model = GetStructureModel(options.file, options.mod)

    if not code: sys.exit(1)

    stream = io.StringIO()

    pio = MMCIFIO()
    pio.set_structure(model)
    pio.save(stream)

    with open(options.output,'w') as of:
        of.write(stream.getvalue())

    stream.close()

