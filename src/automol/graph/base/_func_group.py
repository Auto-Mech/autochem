"""
Use graph structures to identify chemical functional groups

Note: Code requires explicit kekule graphs to work
"""

import itertools

from ._00core import (
    add_bonds,
    atom_keys,
    atom_neighbor_atom_keys,
    atom_symbol_keys,
    atom_symbols,
    atoms_bond_keys,
    atoms_neighbor_atom_keys,
    # atom_unpaired_electrons,
    bond_keys,
    bond_orders,
    explicit,
    # unsaturated_atom_keys
    from_data,
    implicit,
    remove_atoms,
    remove_bonds,
    subgraph,
    ts_reactants_graph_without_stereo,
    union,
)
from ._02algo import branches, isomorphism, rings_atom_keys
from ._03kekule import (
    atom_hybridizations_from_kekule,
    kekule,
    kekules,
    kekules_bond_orders_collated,
    # kekules_bond_orders,
    radical_atom_keys,
    radical_atom_keys_from_kekule,
)
from ._08canon import from_local_stereo, to_local_stereo


# # core functions
class FunctionalGroup:
    """Functional groups"""

    ALKANE = "alkane"
    ALKENE = "alkene"
    ALKYNE = "alkyne"
    ALLENE = "allene"

    ALKOXY = "alkoxy"
    ALKOXY_OC = "alkoxy_oc"
    ALCOHOL = "alcohol"
    PEROXY = "peroxy"
    HYDROPEROXY = "hydroperoxy"
    ETHER = "ether"
    CYCLIC_ETHER = "cyclic_ether"
    ALDEHYDE = "aldehyde"
    KETONE = "ketone"
    ESTER = "ester"
    CARBOX_ACID = "carboxylic_acid"
    HALIDE = "halide"
    THIOL = "thiol"
    BENZYNE="benzyne"
    # TO ADD
    AMINE = "amine"
    AMIDE = "amide"
    NITRO = "nitro"
    METHYL = "methyl"
    PHENYL = "phenyl"
    # new
    BENZENE = "benzene"
    AROMATIC = "aromatic"
    BENZYL = "benzyl"
    FULV = "fulvene"
    CPDYL = "cyclopentadienyl"
    CPD = "cyclopentadiene"
    ACENAPHTHYLENE = "acenaphthylene"
    ACENAPHTHENE = "acenaphthene"
    ACENAPHTHENYL = "acenaphthenyl"
    ACENAPHTHYLENYL = "acenaphthylenyl"
    CPDONE = "cyclopentadienone"
    PHENOXY = "phenoxy"
    CPTYL = "cyclopentenyl"
    CPTOYL = "cyclopentadienonyl"
    FURAN = "furan"
    ARYLVINYLC = "aryl_vinyl_c"
    STYRYL = "styryl"
    PHENYLPEROXY="phenylperoxy"
    PHENYLHYDROPEROXY = "phenylhydroperoxy"
    BENZYLOXY = "benzyloxy"
    BENZYLPEROXY = "benzylperoxy"
    NAPHTHALENE = "naphthalene"
    NAPHTHYL = "naphthyl"
    VINYLACETYLENE = "vinylacetylene"
    ISOBUTENYNYL = "isobutenynyl"
    BUTENYNYL = "butenynyl"
    BUTADIENE= "butadiene"
    BUTADIENYL = "butadienyl"
    ISOBUTADIENYL = "isobutadienyl"
    PROPYNE = "propyne"
    PROPADIENE = "propadiene"
    PROPARGYL = "propargyl"
    ALLYL = "allyl"
    PROPENE = "propene"
    ACETYLENE = "acetylene"
    ETHYNYL = "ethynyl"
    ETHYLENE = "ethylene"
    VINYL = "vinyl"
    ETHANE = "ethane"
    ETHYL="ethyl"


def functional_group_count_dct(gra):
    """Return a dictionary that contains a count of the number
    of each of the functional groups in a species.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: dict[str: int]
    """
    fgrp_dct = functional_group_dct(gra)
    return {
        fgrp: len(grp_idx_lst) for fgrp, grp_idx_lst in fgrp_dct.items() if grp_idx_lst
    }


def functional_group_dct(gra):
    """Determine the functional groups for a given molecule.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: dict[str: tuple(int)]
    """



    # Convert to explicit kekule graph for the functions to work
    gra = kekule(explicit(gra))
    # rings to exclude
    c6_rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=6, accept_notspX=2)
    # Build a dictionary by calling all the functional group functions
    # Certain smaller groups are removed when they are a part of larger groups
    aromatic_grps = aromatic_groups(gra)
    benzene_grps = benzene_groups(gra)
    phenyl_grps = phenyl_groups(gra)

    phenylhydroperoxy_grps = phenylhydroperoxy_groups(gra)
    phenylperoxy_grps=phenylperoxy_groups(gra)
    c5h5o_grps = c5h5o_groups(gra)
    cpd_grps = cyclopentadiene_groups(gra, filterlst=c5h5o_grps)
    fulv_grps = fulvene_groups(gra)
    acenaphthenyl_grps = acenaphthenyl_groups(gra)
    acenaphthylenyl_grps = acenaphthylenyl_groups(gra)
    acenaphthylene_grps = acenaphthylene_groups(gra,filterlst=acenaphthylenyl_grps)
    acenaphthene_grps = acenaphthene_groups(gra)
    styryl_grps=styryl_groups(gra,filterlst=acenaphthylenyl_grps)
    cpdyl_grps = cyclopentadienyl_groups(gra)
    cpdone_grps = cyclopentadienone_groups(gra)
    cptyl_grps = cyclopentenyl_groups(gra)
    furan_grps = furan_groups(gra)
    #Identifying radical chains
    butenynyl_grps = butenynyl_groups(gra)
    isobutenynyl_grps = isobutenynyl_groups(gra)
    butadienyl_grps = butadienyl_groups(gra)
    isobutadienyl_grps = isobutadienyl_groups(gra)
    propargyl_grps = propargyl_groups(gra,
        filterlst=isobutenynyl_grps)
    allyl_grps = allyl_groups_lowestspin(gra, filterlst=cpdyl_grps)
    # allyl_grps = allyl_chain_groups(gra,
        # filterlst=isobutenynyl_grps
        # +isobutadienyl_grps)
    ethynyl_grps = ethynyl_groups(gra,
        filterlst=butenynyl_grps
        +isobutenynyl_grps)
    vinyl_grps = vinyl_groups(gra,
        filterlst=allyl_grps
        +isobutadienyl_grps
        +propargyl_grps
        +isobutenynyl_grps
        +butadienyl_grps
        +butenynyl_grps)
    ethyl_grps=ethyl_groups(gra,
        filterlst=allyl_grps
        +propargyl_grps
        +isobutenynyl_grps
        +isobutadienyl_grps)
    #Identifying non radical chains
    vinylacetylene_grps=vinylacetylene_groups(gra,
        filterlst=butenynyl_grps
        +allyl_grps
        +isobutenynyl_grps)
    butadiene_grps = butadiene_groups(gra,
        filterlst=butadienyl_grps
        +allyl_grps
        +isobutadienyl_grps
        )
    propadiene_grps = propadiene_groups(gra,
        filterlst=propargyl_grps
        +vinyl_grps)
    propyne_grps = propyne_groups(gra,
        filterlst=ethynyl_grps
        +isobutenynyl_grps
        +vinylacetylene_grps)
    propene_grps = propene_groups(gra,
        filterlst=isobutenynyl_grps
        +butenynyl_grps
        +butadienyl_grps
        +ethynyl_grps
        +allyl_grps
        +vinylacetylene_grps
        +butadiene_grps)
    acetylene_grps = acetylene_groups(gra,
        filterlst=isobutenynyl_grps
        +butenynyl_grps
        +propargyl_grps
        +ethynyl_grps
        +propyne_grps
        +vinylacetylene_grps)
    ethylene_grps = ethylene_groups(gra,
        filterlst=isobutenynyl_grps
        +isobutadienyl_grps
        +butadienyl_grps
        +butenynyl_grps
        +allyl_grps
        +propene_grps
        +propadiene_grps
        +butadiene_grps
        +vinylacetylene_grps)
    ethane_grps = ethane_groups(gra,
        filterlst=isobutenynyl_grps
        +butadienyl_grps
        +isobutadienyl_grps
        +butenynyl_grps
        +allyl_grps
        +propargyl_grps
        +propyne_grps
        +propene_grps
        +butadiene_grps
        +vinylacetylene_grps)

    allene_grps = allene_sites(gra, filterlst=allyl_grps)
    alkane_grps = alkane_sites(
        gra,
        filterlst=fulv_grps
        + cpdone_grps
        + cptyl_grps
        + c5h5o_grps
        + furan_grps
        + cpdyl_grps
        + c6_rings
        + allyl_grps
        + acenaphthenyl_grps,
    )
    alkene_grps = alkene_sites(
        gra,
        filterlst=cpdyl_grps
        + cptyl_grps
        + c5h5o_grps
        + c6_rings
        + allyl_grps
        + allene_grps
        + styryl_grps
        + acenaphthylenyl_grps,
    )
    alkyne_grps = alkyne_sites(gra, filterlst=allyl_grps + allene_grps)
    alkoxy_grps = alkoxy_groups(gra)
    peroxy_grps = peroxy_groups(gra,filterlst=phenylperoxy_grps)
    hydroperoxy_grps = hydroperoxy_groups(gra)
    ether_grps = ether_groups(gra)
    cyc_ether_grps = cyclic_ether_groups(gra)
    carbox_acid_grps = carboxylic_acid_groups(gra)
    ester_grps = ester_groups(gra)
    ether_grps = ether_groups(gra, filterlst=ester_grps)
    alcohol_grps = alcohol_groups(gra, filterlst=carbox_acid_grps)
    aldehyde_grps = aldehyde_groups(gra, filterlst=carbox_acid_grps)
    ketone_grps = ketone_groups(gra, filterlst=carbox_acid_grps + ester_grps)
    alkoxy_oc_grps = alkoxy_OC_groups(gra, filterlst=aromatic_grps + alcohol_grps)
    # amine_grps = amine_groups(gra)
    amide_grps = amide_groups(gra)
    nitro_grps = nitro_groups(gra)
    halide_grps = halide_groups(gra)
    thiol_grps = thiol_groups(gra)
    methyl_grps = methyl_groups(gra,filterlst=ethyl_grps)
    amine_grps = amine_groups(gra)
    benzyl_grps = benzyl_groups(gra,
        filterlst = benzene_grps
        + phenyl_grps
        + acenaphthenyl_grps)
    phenoxy_grps = phenoxy_groups(gra)
    aryl_vinyl_c_grps = aryl_vinyl_c_sites(gra,
        filterlst=acenaphthylene_grps
        +acenaphthenyl_grps)
    benzyne_grps = benzyne_groups(gra)
    benzyloxy_grps = benzyloxy_groups(gra)
    benzylperoxy_grps = benzylperoxy_groups(gra)
    naphthalene_grps = naphthalene_groups(gra)
    naphthyl_grps = naphthyl_groups(gra)
    # might have to filter it to remove ketone/oh if carbox acids are ther
    return  {
        FunctionalGroup.ALKANE: alkane_grps,
        FunctionalGroup.ALKENE: alkene_grps,
        FunctionalGroup.ALKYNE: alkyne_grps,
        FunctionalGroup.ALLENE: allene_grps,
        FunctionalGroup.ETHYL: ethyl_grps,
        FunctionalGroup.ETHYNYL: ethynyl_grps,
        FunctionalGroup.VINYL: vinyl_grps,
        FunctionalGroup.ALLYL: allyl_grps,
        FunctionalGroup.PROPARGYL:propargyl_grps,
        FunctionalGroup.BUTADIENYL: butadienyl_grps,
        FunctionalGroup.BUTENYNYL: butenynyl_grps,
        FunctionalGroup.ISOBUTENYNYL: isobutenynyl_grps,
        FunctionalGroup.ISOBUTADIENYL: isobutadienyl_grps,
        FunctionalGroup.VINYLACETYLENE: vinylacetylene_grps,
        FunctionalGroup.BUTADIENE: butadiene_grps,
        FunctionalGroup.PROPADIENE: propadiene_grps,
        FunctionalGroup.PROPYNE: propyne_grps,
        FunctionalGroup.PROPENE: propene_grps,
        FunctionalGroup.ACETYLENE: acetylene_grps,
        FunctionalGroup.ETHYLENE: ethylene_grps,
        FunctionalGroup.ETHANE: ethane_grps,
        FunctionalGroup.ALKOXY: alkoxy_grps,
        FunctionalGroup.ALKOXY_OC: alkoxy_oc_grps,
        FunctionalGroup.PEROXY: peroxy_grps,
        FunctionalGroup.HYDROPEROXY: hydroperoxy_grps,
        FunctionalGroup.ETHER: ether_grps,
        FunctionalGroup.CYCLIC_ETHER: cyc_ether_grps,
        FunctionalGroup.CARBOX_ACID: carbox_acid_grps,
        FunctionalGroup.ESTER: ester_grps,
        FunctionalGroup.ALCOHOL: alcohol_grps,
        FunctionalGroup.ALDEHYDE: aldehyde_grps,
        FunctionalGroup.KETONE: ketone_grps,
        FunctionalGroup.AMIDE: amide_grps,
        FunctionalGroup.NITRO: nitro_grps,
        FunctionalGroup.HALIDE: halide_grps,
        FunctionalGroup.THIOL: thiol_grps,
        FunctionalGroup.METHYL: methyl_grps,
        FunctionalGroup.PHENYL: phenyl_grps,
        FunctionalGroup.AMINE: amine_grps,
        FunctionalGroup.BENZENE: benzene_grps,
        FunctionalGroup.AROMATIC: aromatic_grps,
        FunctionalGroup.BENZYL: benzyl_grps,
        FunctionalGroup.FULV: fulv_grps,
        FunctionalGroup.CPDYL: cpdyl_grps,
        FunctionalGroup.CPD: cpd_grps,
        FunctionalGroup.ACENAPHTHYLENE: acenaphthylene_grps,
        FunctionalGroup.ACENAPHTHENE: acenaphthene_grps,
        FunctionalGroup.ACENAPHTHENYL: acenaphthenyl_grps,
        FunctionalGroup.ACENAPHTHYLENYL: acenaphthylenyl_grps,
        FunctionalGroup.CPDONE: cpdone_grps,
        FunctionalGroup.PHENOXY: phenoxy_grps,
        FunctionalGroup.CPTYL: cptyl_grps,
        FunctionalGroup.CPTOYL: c5h5o_grps,
        FunctionalGroup.FURAN: furan_grps,
        FunctionalGroup.ARYLVINYLC: aryl_vinyl_c_grps,
        FunctionalGroup.BENZYNE: benzyne_grps,
        FunctionalGroup.STYRYL: styryl_grps,
        FunctionalGroup.PHENYLHYDROPEROXY: phenylhydroperoxy_grps,
        FunctionalGroup.PHENYLPEROXY: phenylperoxy_grps,
        FunctionalGroup.BENZYLOXY: benzyloxy_grps,
        FunctionalGroup.BENZYLPEROXY: benzylperoxy_grps,
        FunctionalGroup.NAPHTHALENE: naphthalene_grps,
        FunctionalGroup.NAPHTHYL: naphthyl_grps,
        }


# # finders for overaching types
def is_hydrocarbon_species(gra):
    """Determine if molecule is a hydrocarbon.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: bool
    """
    return bool(set(_unique_atoms(gra)) <= {"C", "H"})


def is_radical_species(gra):
    """Determine if molecule is a radical species.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: bool
    """
    return bool(radical_atom_keys(gra))


# # finders for reactive sites and groups
def alkane_sites(gra, filterlst=()):
    """Determine the location alkane groups
        as single C-C bonds (i.e., methane/methyl are excluded)
        exclude also: allyl grps, aromatic grps, any non-sp3 carbon
    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple
    """
    hyb_dct = atom_hybridizations_from_kekule(gra)
    non_sp3 = tuple(atm for atm in hyb_dct if hyb_dct[atm] != 3)
    cc1_bnds = bonds_of_type(gra, symb1="C", symb2="C", mbond=1)
    cc1_bnds = _filter_idxs(cc1_bnds, filterlst=filterlst)
    # delete bond if both are non-sp3 carbons
    # maybe classify according to : primary, secondary, tertiary?
    cc1_bnds = tuple(bnd for bnd in cc1_bnds if not all(atm in non_sp3 for atm in bnd))
    return cc1_bnds


def alkene_sites(gra, filterlst=()):
    """Determine the location alkene groups
        exclude also: allyl grps, aromatic grps
    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple
    """
    cc2_bnds = bonds_of_type(gra, symb1="C", symb2="C", mbond=2)
    cc2_bnds = _filter_idxs(cc2_bnds, filterlst=filterlst)
    return cc2_bnds


def alkyne_sites(gra, filterlst=()):
    """Determine the location alkyne groups
        exclude allyl resonances
    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple
    """
    cc3_bnds = bonds_of_type(gra, symb1="C", symb2="C", mbond=3)
    cc3_bnds = _filter_idxs(cc3_bnds, filterlst=filterlst)

    return cc3_bnds


def allene_sites(gra, filterlst=()):
    """determine the location of allene groups

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple
    """
    cc2_bnds = bonds_of_type(gra, symb1="C", symb2="C", mbond=2)
    double_bonds = _filter_idxs(cc2_bnds, filterlst=filterlst)

    return adjacent_grps(gra, double_bonds, double_bonds)

def aryl_vinyl_c_sites(gra, filterlst=()):
    """Determine the location of alpha carbons: a carbon C1 bonded by a
    single bond to an aromatic atom and by a double bond to another carbon,
    i.e. *-A1-C1=C-*

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :param filterlst: groups whose atoms must be excluded
    :rtype: tuple[tuple[int]]  (one 1-tuple per C1)
    """
    atms, bnds = gra[0], gra[1]

    # atoms belonging to the aromatic rings
    arom_atms = set(itertools.chain(*aromatic_groups(gra)))
    # atoms to exclude
    excl_atms = set(itertools.chain(*filterlst))

    # neighbours of each atom, with the bond order
    nbrs = {idx: [] for idx in atms}
    for bnd, (order, _) in bnds.items():
        i, j = tuple(bnd)
        nbrs[i].append((j, order))
        nbrs[j].append((i, order))

    sites = []
    for idx, (symb, *_) in atms.items():
        # C1 must be a carbon, outside the ring and not excluded
        if symb != "C" or idx in arom_atms or idx in excl_atms:
            continue
        # single bond to an aromatic atom
        bonded_to_ring = any(
            nbr in arom_atms and order == 1 for nbr, order in nbrs[idx])
        # double bond to another (non-aromatic) carbon
        bonded_to_alkene = any(
            order == 2 and atms[nbr][0] == "C" and nbr not in arom_atms
            for nbr, order in nbrs[idx])
        if bonded_to_ring and bonded_to_alkene:
            sites.append((idx,))

    return tuple(sorted(sites))

# def propyne_sites(gra):
    # """determine the location of propyne groups

    # :param gra: molecular graph
    # :type gra: molecular graph data structure
    # :rtype: tuple
    # """
    # single_bonds = alkane_sites(gra)
    # triple_bonds = alkyne_sites(gra)
    # # check adjacent groups among those tested
    # return adjacent_grps(gra, single_bonds, triple_bonds)

# Finders for long substituents chains, using a common function _chain_groups

def _chain_groups(
    gra, orders, filterlst=(), anchor_grps=None, whole_species=False
):
    """Find the acyclic, non-radical carbon chains whose consecutive bond
    orders are `orders`.

    :param gra: molecular graph (kekule, explicit)
    :param orders: bond orders along the chain, e.g. (3, 1, 2) = C#C-C=C
    :param filterlst: groups whose atoms must be excluded
    :param anchor_grps: groups (tuple of tuples of atoms, e.g. the aromatic
        rings) to which the chain must be bonded. If given, a site is
        accepted only when one of its two end carbons is bonded to an atom
        of these groups
    :param whole_species: if True, a site is also accepted when it contains
        all the heavy atoms of the species (the species is the chain)
    :rtype: tuple[tuple[int]]  carbons in the order of the pattern
    """
    atms = gra[0]
    neigh_dct = atoms_neighbor_atom_keys(gra)
    val = _atom_valences(gra)
    ring_atms = set(itertools.chain(*rings_atom_keys(gra)))
    used = set(itertools.chain(*filterlst))
    anchor = (
        None if anchor_grps is None
        else set(itertools.chain(*anchor_grps))
    )
    heavy_atms = {k for k, (symb, *_) in atms.items() if symb != "H"}

    allowed = {
        k for k, (symb, *_) in atms.items()
        if symb == "C" and k not in ring_atms and k not in used}

    grps = ()
    for site in _carbon_chain_sites(gra, orders, allowed):
        if set(site) & used:  # greedy: overlap with an accepted site
            continue
        # no radical on the chain atoms (all valences must be 4)
        if any(val[k] != 4 for k in site):
            continue
        if anchor is not None:
            is_anchored = any(
                nbr in anchor
                for end in (site[0], site[-1])
                for nbr in neigh_dct[end]
            )
            is_whole = whole_species and set(site) == heavy_atms
            if not (is_anchored or is_whole):
                continue
        grps += (site,)
        used |= set(site)

    return grps


def vinylacetylene_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Vinylacetylene groups: C#C-C=C (C4)"""
    return _chain_groups(gra, (3, 1, 2), filterlst, anchor_grps, whole_species)


def butadiene_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Butadiene groups: C=C-C=C (C4)"""
    return _chain_groups(gra, (2, 1, 2), filterlst, anchor_grps, whole_species)


def propadiene_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Propadiene (allene) groups: C=C=C (C3)"""
    return _chain_groups(gra, (2, 2), filterlst, anchor_grps, whole_species)


def propyne_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Propyne groups: C#C-C (C3)"""
    return _chain_groups(gra, (3, 1), filterlst, anchor_grps, whole_species)


def propene_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Propene groups: C=C-C (C3)"""
    return _chain_groups(gra, (2, 1), filterlst, anchor_grps, whole_species)


def acetylene_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Acetylene groups: C#C (C2)"""
    return _chain_groups(gra, (3,), filterlst, anchor_grps, whole_species)


def ethylene_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Ethylene groups: C=C (C2)"""
    return _chain_groups(gra, (2,), filterlst, anchor_grps, whole_species)


def ethane_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Ethane groups: C-C (C2)"""
    return _chain_groups(gra, (1,), filterlst, anchor_grps, whole_species)

#End of chain finders

# Finders for linear radicals
def _oriented_chain_paths(gra, orders, allowed):
    """All the simple carbon paths whose consecutive bond orders are
    `orders`, in both directions (duplicates are kept), so that the position
    of the radical along the path can be tested.
    """
    nbrs = {k: [] for k in allowed}
    for bnd, (order, _) in gra[1].items():
        i, j = tuple(bnd)
        if i in allowed and j in allowed:
            nbrs[i].append((j, order))
            nbrs[j].append((i, order))

    paths = []

    def _walk(path):
        if len(path) == len(orders) + 1:
            paths.append(tuple(path))
            return
        for nxt, order in nbrs[path[-1]]:
            if order == orders[len(path) - 1] and nxt not in path:
                _walk(path + [nxt])

    for start in nbrs:
        _walk([start])

    return sorted(paths)


def _radical_chain_groups(
    gra, alternatives, filterlst=(), anchor_grps=None, whole_species=False
):
    """Find the acyclic carbon chains of a radical.

    :param gra: molecular graph (kekule, explicit)
    :param alternatives: resonance forms, as ((bond orders, radical position), ...)
    :param filterlst: groups whose atoms must be excluded
    :param anchor_grps: groups (e.g. the aromatic rings) to which the chain
        must be bonded through one of its two end carbons
    :param whole_species: also accept a chain that contains all the heavy
        atoms of the species
    :rtype: tuple[tuple[int]]  carbons in the order of the matching form
    """
    atms = gra[0]
    neigh_dct = atoms_neighbor_atom_keys(gra)
    val = _atom_valences(gra)
    ring_atms = set(itertools.chain(*rings_atom_keys(gra)))
    used = set(itertools.chain(*filterlst))
    anchor = (
        None if anchor_grps is None
        else set(itertools.chain(*anchor_grps))
    )
    heavy_atms = {k for k, (symb, *_) in atms.items() if symb != "H"}

    allowed = {
        k for k, (symb, *_) in atms.items()
        if symb == "C" and k not in ring_atms and k not in used}

    grps = ()
    for orders, rad_pos in alternatives:
        for site in _oriented_chain_paths(gra, orders, allowed):
            if set(site) & used:
                continue
            # the radical (valence 3) sits at rad_pos, all the others are 4
            if any(
                val[k] != (3 if pos == rad_pos else 4)
                for pos, k in enumerate(site)
            ):
                continue
            if anchor is not None:
                is_anchored = any(
                    nbr in anchor
                    for end in (site[0], site[-1])
                    for nbr in neigh_dct[end]
                )
                is_whole = whole_species and set(site) == heavy_atms
                if not (is_anchored or is_whole):
                    continue
            grps += (site,)
            used |= set(site)

    return grps

def ethyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Ethyl radical: C-C•"""
    return _radical_chain_groups(
        gra, (((1,), 1),), filterlst, anchor_grps, whole_species)

def ethynyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Ethynyl radical: C#C•"""
    return _radical_chain_groups(
        gra, (((3,), 1),), filterlst, anchor_grps, whole_species)


def vinyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Vinyl radical: C=C•"""
    return _radical_chain_groups(
        gra, (((2,), 1),), filterlst, anchor_grps, whole_species)


def allyl_chain_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Allyl radical: C=C-C•  (resonance: •C-C=C is the same path read backwards)"""
    return _radical_chain_groups(
        gra, (((2, 1), 2),), filterlst, anchor_grps, whole_species)


def propargyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Propargyl radical: C#C-C• ⇄ propadienyl C=C=C•"""
    return _radical_chain_groups(
        gra, (((3, 1), 2), ((2, 2), 2)), filterlst, anchor_grps, whole_species)


def butadienyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Buta-1,3-dien-1-yl radical (n-C4H5): C•=C-C=C"""
    return _radical_chain_groups(
        gra, (((2, 1, 2), 0),), filterlst, anchor_grps, whole_species)


def butenynyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """n-C4H3 radicals: C#C-C=C• or C•#C-C=C"""
    return _radical_chain_groups(
        gra, (((3, 1, 2), 3), ((3, 1, 2), 0)), filterlst, anchor_grps, whole_species)

def isobutadienyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """Buta-1,3-dien-2-yl radical (i-C4H5): C=C-C•=C"""
    return _radical_chain_groups(
        gra, (((2, 1, 2), 2),), filterlst, anchor_grps, whole_species)

def isobutenynyl_groups(gra, filterlst=(), anchor_grps=None, whole_species=False):
    """i-C4H3 radical: C#C-C•=C ⇄ butatrienyl C•=C=C=C"""
    return _radical_chain_groups(
        gra, (((3, 1, 2), 2), ((2, 2, 2), 0)), filterlst, anchor_grps, whole_species)
# End of finders for linear radicals



def alcohol_groups(gra, filterlst=()):
    """Determine the location of alcohol groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-O-H atoms
    of the group: (C-idx, O-idx, H-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    alc_grps = two_bond_idxs(gra, symb1="C", cent="O", symb2="H")
    alc_grps = _filter_idxs(alc_grps, filterlst=filterlst)
    # return only the OH group
    alc_grps = tuple((atms[1], atms[2]) for atms in alc_grps)
    # tuple([(atms[1], atms[2]) for atms in alc_grps])
    return alc_grps


def alkoxy_groups(gra):
    """Determine the location of alkoxy groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-O atoms
    of the group: (C-idx, O-idx).

    Here the O-idx corresponds to a radical site.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    alkox_grps = tuple()

    rad_keys = radical_atom_keys(gra)

    co_bonds = bonds_of_type(gra, symb1="C", symb2="O", mbond=1)
    for co_bond in co_bonds:
        c_idx, o_idx = co_bond
        if o_idx in rad_keys:
            alkox_grps += ((c_idx, o_idx),)

    return alkox_grps


def alkoxy_OC_groups(gra, filterlst=()):
    """Determine the location of alkoxy groups O-R. The locations are
    specified as tuple-of-tuple of idxs indicating the O-C atoms
    of the group: (O-idx, C-idx).
    the C in the bond must be sp3

    only molecular groups are accepted

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """
    alkox_grps = tuple()
    israd = is_radical_species(gra)
    hyb_dct = atom_hybridizations_from_kekule(gra)
    oc_bonds = bonds_of_type(gra, symb1="O", symb2="C", mbond=1)
    for oc_bond in oc_bonds:
        o_idx, c_idx = oc_bond
        if not israd and hyb_dct[c_idx] == 3:
            alkox_grps += ((o_idx, c_idx),)
    alkox_grps = _filter_idxs(alkox_grps, filterlst=filterlst)
    return alkox_grps


def peroxy_groups(gra,filterlst=()):
    """Determine the location of peroxy groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-O-O atoms
    of the group: (C-idx, O-idx, O-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """
    excl_atms = set(itertools.chain(*filterlst))
    coo_r_grps = tuple()

    rad_idxs = radical_atom_keys(gra)

    coo_grps = two_bond_idxs(gra, symb1="C", cent="O", symb2="O")
    for coo_grp in coo_grps:
        c_idx, o1_idx, o2_idx = coo_grp
        if o2_idx in rad_idxs and c_idx not in excl_atms:
            coo_r_grps += ((c_idx, o1_idx, o2_idx),)

    return coo_r_grps


def hydroperoxy_groups(gra):
    """Determine the location of hydroperoxy groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-O-O-H atoms
    of the group: (C-idx, O-idx, O-idx, H-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    cooh_grps = tuple()

    coo_grps = two_bond_idxs(gra, symb1="C", cent="O", symb2="O")
    for coo_grp in coo_grps:
        (
            c_idx,
            o1_idx,
            o2_idx,
        ) = coo_grp
        o2_neighs = neighbors_of_type(gra, o2_idx, symb="H")
        if o2_neighs:
            cooh_grps += ((c_idx, o1_idx, o2_idx, o2_neighs[0]),)

    return cooh_grps


def ether_groups(gra, filterlst=()):
    """Determine the location of ether groups. The locations are
    specified as tuple of idxs indicating the C-O-C atoms
    of the group: (C-idx, O-idx, C-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    ether_grps = tuple()

    # Determing the indices of all rings in the molecule

    _ring_idxs = rings_atom_keys(gra)

    coc_grps = two_bond_idxs(gra, symb1="C", cent="O", symb2="C")
    for coc_grp in coc_grps:
        c1_idx, o_idx, c2_idx = coc_grp
        if not _ring_idxs:
            ether_grps += ((c1_idx, o_idx, c2_idx),)
        else:
            for idxs in _ring_idxs:
                if not set(coc_grp) <= set(idxs):
                    ether_grps += ((c1_idx, o_idx, c2_idx),)

    ether_grps = _filter_idxs(ether_grps, filterlst=filterlst)

    return ether_grps


def cyclic_ether_groups(gra):
    """Determine the location of cyclic ether groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-O-C atoms
    of the group: (C-idx, O-idx, C-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    cyc_ether_grps = tuple()

    # Determing the indices of all rings in the molecule
    _ring_idxs = rings_atom_keys(gra)

    coc_grps = two_bond_idxs(gra, symb1="C", cent="O", symb2="C")
    for coc_grp in coc_grps:
        c1_idx, o_idx, c2_idx = coc_grp
        if _ring_idxs:
            for idxs in _ring_idxs:
                if set(coc_grp) <= set(idxs):
                    cyc_ether_grps += ((c1_idx, o_idx, c2_idx),)

    return cyc_ether_grps


def aldehyde_groups(gra, filterlst=()):
    """Determine the location of aldehyde groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-O atoms
    of the group: (C-idx, O-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    ald_grps = tuple()

    co_bonds = bonds_of_type(gra, symb1="C", symb2="O", mbond=2)
    for co_bond in co_bonds:
        c_idx, o_idx = co_bond
        c_neighs = neighbors_of_type(gra, c_idx, symb="H")
        if c_neighs:
            ald_grps += ((c_idx, o_idx),)

    ald_grps = _filter_idxs(ald_grps, filterlst=filterlst)

    return ald_grps


def ketone_groups(gra, filterlst=()):
    """Determine the location of ketone groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-O atoms
    of the group: (C-idx, O-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    ket_grps = tuple()

    co_bonds = bonds_of_type(gra, symb1="C", symb2="O", mbond=2)
    for co_bond in co_bonds:
        c_idx, o_idx = co_bond
        c_neighs = neighbors_of_type(gra, c_idx, symb="H")
        if not c_neighs:
            ket_grps += ((c_idx, o_idx),)

    ket_grps = _filter_idxs(ket_grps, filterlst=filterlst)

    return ket_grps


def sulfanyl_groups(gra, filterlst=()):
    """Determine the location of sulfanyl groups. The locations are
    specified as tuple-of-tuple of idxs indicating the S-O atoms
    of the group: (S-idx, O-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    sul_grps = tuple()

    so_bonds = bonds_of_type(gra, symb1="S", symb2="O", mbond=1)
    for so_bond in so_bonds:
        s_idx, o_idx = so_bond
        c_neighs = neighbors_of_type(gra, s_idx, symb="H")
        if not c_neighs:
            sul_grps += ((s_idx, o_idx),)

    sul_grps = _filter_idxs(sul_grps, filterlst=filterlst)

    return sul_grps


def ester_groups(gra):
    """Determine the location of ester groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C(O)-O-C atoms
    of the group: (C-idx, O-idx, O-idx, C-idx).

    Likely identifies anhydrides as an ester.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    ester_grps = tuple()

    ether_grps = ether_groups(gra)
    ket_grps = ketone_groups(gra)

    for egrp, kgrp in itertools.product(ether_grps, ket_grps):
        c1_idx, o_idx, c2_idx = egrp

        ket_o_idx = ket_c_idx = term_c_idx = None
        if c1_idx in kgrp:
            ket_o_idx = kgrp[1]
            ket_c_idx, term_c_idx = c1_idx, c2_idx
        elif c2_idx in kgrp:
            ket_o_idx = kgrp[1]
            ket_c_idx, term_c_idx = c2_idx, c1_idx

        if ket_o_idx is not None and ket_c_idx is not None:
            ester_grps += ((ket_o_idx, ket_c_idx, o_idx, term_c_idx),)

    return ester_grps


def carboxylic_acid_groups(gra):
    """Determine the location of ester groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C(O)-O-H atoms
    of the group: (C-idx, O-idx, O-idx, H-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    carbox_grps = tuple()

    alc_grps = alcohol_groups(gra)
    ket_grps = ketone_groups(gra)

    for agrp, kgrp in itertools.product(alc_grps, ket_grps):
        c_idx_set = list(set(agrp) & set(kgrp))
        if c_idx_set:
            ca_idx, oa_idx, ha_idx = agrp
            _, ok_idx = kgrp
            carbox_grps += ((ok_idx, ca_idx, oa_idx, ha_idx),)

    return carbox_grps


def amide_groups(gra):
    """Determine the location of amide groups. The locations are
    specified as tuple-of-tuple of idxs indicating the N-O-C atoms
    of the group: (N-idx, O-idx, C-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    amide_grps = tuple()

    ket_grps = ketone_groups(gra)
    noc_grps = two_bond_idxs(gra, symb1="N", cent="O", symb2="C")

    for noc_grp in noc_grps:
        n_idx, o_idx, c_idx = noc_grp
        if (c_idx, o_idx) in ket_grps:
            amide_grps += ((n_idx, o_idx, c_idx),)

    return amide_grps


def methyl_groups(gra, filterlst=()):
    """Determine the location of methyl groups. The locations are
    specified as tuple-of-tuple of idxs indicating the -CH3 atoms
    of the group: (C-idx, H-idx, H-idx, H-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """
    methyl_grps = tuple()
    ch_bonds = bonds_of_type(gra, symb1="C", symb2="H", mbond=1)
    for ch_x, ch_y, ch_z in itertools.combinations(ch_bonds, r=3):
        c_x, h_x = ch_x
        c_y, h_y = ch_y
        c_z, h_z = ch_z
        if c_x == c_y and c_x == c_z:
            methyl_grps += ((c_x, h_x, h_y, h_z),)

    methyl_grps = _filter_idxs(methyl_grps, filterlst=filterlst)

    return methyl_grps


def amine_groups(gra):
    """Determine the location of amine groups. The locations are
    specified as tuple-of-tuple of idxs indicating the -CH3 atoms
    of the group: (N-idx, H-idx, H-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """
    amine_grps = tuple()
    nh_bonds = bonds_of_type(gra, symb1="N", symb2="H", mbond=1)
    for nh_x, nh_y in itertools.combinations(nh_bonds, r=2):
        n_x, h_x = nh_x
        n_y, h_y = nh_y
        if n_x == n_y:
            amine_grps += ((n_x, h_x, h_y),)
    return amine_grps


def nitro_groups(gra):
    """Determine the location of nitro groups. The locations are
    specified as tuple-of-tuple of idxs indicating the O-N-O atoms
    of the group: (N-idx, O-idx, O-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    return two_bond_idxs(gra, symb1="O", cent="N", symb2="O", allow_cent_conn=True)


def halide_groups(gra):
    """Determine the location of halide groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-X atoms
    of the group: (C-idx, X-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    hal_grps = tuple()

    symb_idx_dct = atom_symbol_keys(gra)

    for symb in ("F", "Cl", "Br", "I"):
        hal_idxs = symb_idx_dct.get(symb, ())
        for hal_idx in hal_idxs:
            hal_neighs = neighbors_of_type(gra, hal_idx, symb="C")
            if not hal_neighs:
                hal_neighs = neighbors_of_type(gra, hal_idx, symb="S")
                hal_neighs += neighbors_of_type(gra, hal_idx, symb="B")
                hal_neighs += neighbors_of_type(gra, hal_idx, symb="O")
                hal_neighs += neighbors_of_type(gra, hal_idx, symb="N")
            if hal_neighs:
                hal_grps += ((hal_neighs[0], hal_idx),)
            else:
                hal_grps += ((None, hal_idx),)

    return hal_grps


def phenyl_groups(gra):
    """Determine the location of phenyl groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-X atoms
    of the group: (C-idx, X-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """

    # A1-R: aromatic ring with sigma radical

    phenyl_grps = ()
    aro_grps = aromatic_groups(gra)
    if len(aro_grps) > 0:
        # check that radical is on atom of the group
        for aro_grp in aro_grps:
            # one of the carbons must have up to 2 neighbors / 2 bonds
            bd_keys = atoms_bond_keys(gra)
            if any(len(bd_keys[atm]) == 2 for atm in aro_grp):
                phenyl_grps += (aro_grp,)

    return phenyl_grps


def benzene_groups(gra):
    """determine location of benzene (molecular) groups as keus of heavy atoms

    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    benz_grps = ()
    aro_grps = aromatic_groups(gra)
    if len(aro_grps) > 0:
        # check if radical or molecule
        if not is_radical_species(gra):
            benz_grps = aro_grps

    return benz_grps

def benzyne_groups(gra, filterlst=()):
    """Determine the location of benzyne groups: six-membered carbon rings
    with one triple bond and two double bonds in alternation,
    like this: C1#C2-C3=C4-C5=C6-C1

    :param gra: molecular graph (kekule)
    :type gra: molecular graph data structure
    :param filterlst: groups whose atoms must be excluded
    :rtype: tuple[tuple[int]]  (ring atoms, starting from the triple bond)
    """
    excl_atms = set(itertools.chain(*filterlst))
    cc3_bnds = bonds_of_type(gra, symb1="C", symb2="C", mbond=3)
    cc2_bnds = bonds_of_type(gra, symb1="C", symb2="C", mbond=2)

    candidates = ring_by_size_and_hyb(
        gra, hyb=2, ring_size=6, accept_notspX=2)

    found = ()
    for rng in candidates:
        rset = set(rng)
        if rset & excl_atms:
            continue
        trip = [b for b in cc3_bnds if set(b) <= rset]
        doub = [b for b in cc2_bnds if set(b) <= rset]
        if len(trip) != 1 or len(doub) != 2:
            continue

        # the two double bonds must not touch the triple bond atoms
        # and must not share atoms with each other (alternation)
        t_atms = set(trip[0])
        d1, d2 = set(doub[0]), set(doub[1])
        if (d1 | d2) & t_atms or d1 & d2:
            continue

        # order the ring starting from the triple bond
        path = list(trip[0])
        while len(path) < 6:
            nxt = next(
                k for k in rng
                if k not in path
                and frozenset({path[-1], k}) in gra[1])
            path.append(nxt)
        found += (tuple(path),)

    return found

def styryl_groups(gra, filterlst=()):
    """Determine the location of BETA ! styryl groups (beta): an aromatic ring
    bonded to a carbon C1 that is double bonded to a radical carbon C2,
    i.e. *-A1-C1=C2•

    :param gra: molecular graph (kekule, explicit)
    :type gra: molecular graph data structure
    :param filterlst: groups whose atoms must be excluded
    :rtype: tuple[tuple[int]]  (C1, C2) for each site
    """
    arom_atms = set(itertools.chain(*aromatic_groups(gra)))
    excl_atms = set(itertools.chain(*filterlst))
    rad_atms = radical_atom_keys_from_kekule(gra)
    cc2_bnds = bonds_of_type(gra, symb1="C", symb2="C", mbond=2)

    sites = []
    # C1: carbon bonded to the ring and double bonded to another carbon
    for (c1,) in aryl_vinyl_c_sites(gra, filterlst=filterlst):
        for bnd in cc2_bnds:
            if c1 not in bnd:
                continue
            (c2,) = set(bnd) - {c1}
            if (
                c2 in rad_atms
                and c2 not in arom_atms
                and c2 not in excl_atms
            ):
                sites.append((c1, c2))

    return tuple(sorted(sites))


def benzyl_groups(gra, filterlst=()):
    """Determine location of benzyl groups as keys of heavy atoms
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    bzyl_grps = tuple()
    if len(filterlst) > 0:
        return bzyl_grps
    # multiple kekules to check for resonance
    all_bd_ords = kekules_bond_orders_collated(gra)
    # get sp2 rings
    arom_grps = aromatic_groups(gra)
    cpdyl_grps = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=1)
    all_sp2_rings = tuple(itertools.chain(*arom_grps + cpdyl_grps))
    # check that the lateral group is a C, NOT part of an aromatic ring
    # AND that it can resonate on the bond with the ring
    # ngb_atms_dct = atoms_neighbor_atom_keys(gra)

    for aro_grp in arom_grps:
        for atm in aro_grp:
            sub_atm = [
                natm
                for natm in neighbors_of_type(gra, atm, "C")
                if natm not in all_sp2_rings
            ]
            if len(sub_atm) > 0:
                bd_ords = all_bd_ords[frozenset({atm, sub_atm[0]})]
                if 1 in bd_ords and 2 in bd_ords:
                    # can be of both order 1 and 2: resonant
                    bzyl_grps += (aro_grp + (sub_atm[0],),)
                    # add atom to the aromatic group
                    # # => this will define the benzyl group

    return bzyl_grps


def cyclopentenyl_groups(gra):
    """Determine location of cyclopentenyl-like groups as keys of heavy atoms
    e.g., CYC5H7
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    cptyl_grps = tuple()
    # 5-membered rings with at least 1 double bond
    cpd_rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=3)
    # 5-membered rings with at least 3 sp3 carbons
    cpt_rings = ring_by_size_and_hyb(gra, hyb=3, ring_size=5, accept_notspX=2)
    # intersection
    cpd_rings_new = tuple(set(cpd_rings).intersection(cpt_rings))
    # allyl groups
    allyl_grps = allyl_groups(gra)
    # if ring has allyl-like resonance: it will be cptyl
    for ring in cpd_rings_new:
        # controlla che sia subset
        if any(set(allyl_grp).issubset(ring) for allyl_grp in allyl_grps):
            cptyl_grps += (ring,)

    return cptyl_grps


def c5h5o_groups(gra):
    """Determine location of c5h5o-like groups as keys of heavy atoms
    e.g., CYC5H5O InChI=1S/C5H5O/c6-5-3-1-2-4-5/h1-3H,4H2

    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """

    # 5-MEMBERED RINGS WITH AT LEAST ONE DOUBLE BOND
    # LATERAL GROUP IS OXYGEN AND IT NEEDS TO RESONATE WITH THE REST OF THE RING
    # OXYGEN WILL BE IDENTIFIED AS RADICAL IN THE REST OF THE STRUCTURE

    # multiple kekules to check for resonance
    all_bd_ords = kekules_bond_orders_collated(gra)
    # get sp2 rings
    cpd_rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=3)
    # check that the lateral group is a O
    # AND that it can resonate on the bond with the ring

    c5h5o_grps = resonant_oxygens(gra, cpd_rings, all_bd_ords)

    return c5h5o_grps


def cyclopentadienyl_groups(gra):
    """Determine location of cyclopentadienyl-like groups as keys of heavy atoms
    CHECK: C12H8, INDENYL, INDENE, C12H7
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    cpdyl_grps = ()

    # get c5-memebered rings with at least two double bonds
    cpd_rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=1)

    # radicals- exclude those on atoms involved in double bonds
    # so you are automatically excluding also sigma radicals as in C12H7
    hyb_dct = atom_hybridizations_from_kekule(gra)
    all_rad_keys = radical_atom_keys(gra)
    pi_rad_keys = [rad for rad in all_rad_keys if hyb_dct[rad] != 2]
    # checks all implied in: c5 ring with at least 4 double bonds,
    # and check on radical that is not sigma
    # 1) resonance stabilization
    # 2) radical can be on the ring
    # 3) radical is not sigma

    for cpdyl_rng in cpd_rings:
        can_be_pi_rad = any(atm in pi_rad_keys for atm in cpdyl_rng)
        if can_be_pi_rad:
            cpdyl_grps += (cpdyl_rng,)

    return cpdyl_grps


def allyl_groups(gra):
    """Determine location of allyl groups
    if adjacent allyl-types, e.g., in benzyl., terbutyl
    check all resonant structures
    warning: in aromatic radicals, relatively unstable structures can also arise
    (e.g., in phenyl can also have an allylic-like form)
    if you want only the most stable resonance structure analyzed,
    use allyl_groups_lowestspin
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys

    """

    def pairwise_bd_ords_check(bds_ords, ngb_rads):
        """check pairwise bonds of type single-double,
        and sigle has a res. radical on it"""
        flag = False
        for i, ord0 in enumerate(bds_ords[0]):
            bds_ords1 = bds_ords[1]
            ngb_rads0, ngb_rads1 = ngb_rads
            # one single and one double bond,
            # where the rad on the single bond is resonant
            if (
                ord0 == 1
                and ngb_rads0[i] == 1
                and bds_ords1[i] == 2
                and ngb_rads1[i] == 0
            ):
                flag = True
            elif (
                ord0 == 2
                and ngb_rads0[i] == 0
                and ngb_rads1[i] == 1
                and bds_ords1[i] == 1
            ):
                flag = True

        return flag

    all_rad_keys = radical_atom_keys(gra)
    # exclude radicals immediately
    if len(all_rad_keys) == 0:
        return ()

    allyl_grps = ()
    kgras = kekules(gra)
    kgra_rads = []
    for kgra in kgras:
        hyb_dct = atom_hybridizations_from_kekule(kgra)
        rad_dct = radical_atom_keys_from_kekule(kgra)
        # only sp3 carbons can have allyl-like resonance
        kgra_rads.append([rad for rad in rad_dct if hyb_dct[rad] == 3])
    all_bd_ords = kekules_bond_orders_collated(gra)

    carbons = atom_keys(gra, symb="C")
    # list of whether the carbon is a radical in each res. structure
    all_carb_israd = ()
    for carb in carbons:
        all_carb_israd += (
            tuple(1 if carb in kgra_rad else 0 for kgra_rad in kgra_rads),
        )

    for carb in carbons:
        # carbon neighbors
        ngbs = atom_neighbor_atom_keys(gra, carb, symb="C")
        if len(ngbs) < 2:
            continue

        res_allyl_atoms = (carb,)
        bds_ords = []
        ngb_rads = []
        for ngb in ngbs:
            bd_ords = all_bd_ords[frozenset({carb, ngb})]
            if 1 in bd_ords and 2 in bd_ords:
                res_allyl_atoms += (ngb,)
                bds_ords.append(bd_ords)
                ngb_rads.append(all_carb_israd[ngb])

        if len(res_allyl_atoms) == 3:
            flag = pairwise_bd_ords_check(bds_ords, ngb_rads)

        elif len(res_allyl_atoms) == 4:
            bds_ords_comb = list(itertools.combinations(bds_ords, 2))
            ngb_rads_comb = list(itertools.combinations(ngb_rads, 2))
            flags = []
            for bds_ords, ngb_rads in zip(bds_ords_comb, ngb_rads_comb):
                flags.append(pairwise_bd_ords_check(bds_ords, ngb_rads))
            flag = bool(True in flags)
        else:
            continue
        if flag is True:
            allyl_grps += (res_allyl_atoms,)

    return allyl_grps


def allyl_groups_lowestspin(gra, filterlst=()):
    """Determine location of allyl groups
    if adjacent allyl-types, e.g., in benzyl., terbutyl
    only for the most stable resonant structure
    warning: does not detect it for oxygenated structures such as phenoxy radical
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys

    """
    allyl_grps = ()
    # hyb dct
    hyb_dct = atom_hybridizations_from_kekule(gra)
    # bond orders
    bd_ords = bond_orders(gra)
    # sp3 radical atom keys
    rad_dct = radical_atom_keys(gra)
    rad_dct = [rad for rad in rad_dct if hyb_dct[rad] == 3]

    # restrict to sp2 carbons in the middle of allyl group (sp2, not radical)
    sp2carbons = [
        carb
        for carb in atom_keys(gra, symb="C")
        if hyb_dct[carb] == 2 and carb not in rad_dct
    ]
    for carb in sp2carbons:
        # carbon neighbors
        ngbs = atom_neighbor_atom_keys(gra, carb, symb="C")
        if len(ngbs) < 2:
            continue

        res_allyl_atoms = (carb,)
        for ngb in ngbs:
            if (
                bd_ords[frozenset({carb, ngb})] == 2
                and ngb not in rad_dct
                or bd_ords[frozenset({carb, ngb})] == 1
                and ngb in rad_dct
            ):
                res_allyl_atoms += (ngb,)

        if len(res_allyl_atoms) >= 3:
            allyl_grps += (res_allyl_atoms,)

    allyl_grps = _filter_idxs(allyl_grps, filterlst=filterlst)
    return allyl_grps


def cyclopentadiene_groups(gra, filterlst=()):
    """Determine location of cyclopentadiene-like groups as keys of heavy atoms
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    cpd_grps = tuple()

    if len(filterlst) > 0:
        return cpd_grps
    # get 5-memebered rings with at least two double bonds
    cpd_rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=1)
    # needs at least 1 sp3 atom
    cpt_rings = ring_by_size_and_hyb(gra, hyb=3, ring_size=5, accept_notspX=4)
    # intersection between these lists
    cpd_rings = tuple(set(cpd_rings).intersection(cpt_rings))
    # all atoms in ring have to be carbons
    atm_symb_dct = atom_symbols(gra)
    # exclude ring if it has radicals in it
    all_rad_keys = radical_atom_keys(gra)
    # exclude if lateral groups have only non-H atoms?
    for cpd_rng in cpd_rings:
        if not all(atm_symb_dct[atm] == "C" for atm in cpd_rng):
            continue
        if not any(atm in all_rad_keys for atm in cpd_rng):
            cpd_grps += (cpd_rng,)

    return cpd_grps


def furan_groups(gra):
    """Determine location of furan-like groups as keys of heavy atoms
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    c5_grps = ()

    # get 5-memebered rings with at least two double bonds
    c5_rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=1)
    # all atoms in ring have to be carbons
    atm_symb_dct = atom_symbols(gra)
    # exclude ring if it has radicals in it
    all_rad_keys = radical_atom_keys(gra)
    # include if it has 4 carbons and one oxygen
    for c5_rng in c5_rings:
        symbs = [atm_symb_dct[atm] for atm in c5_rng]
        if symbs.count("C") != 4 or symbs.count("O") != 1:
            continue
        if not any(atm in all_rad_keys for atm in c5_rng):
            c5_grps += (c5_rng,)

    return c5_grps


def C5_dbl_bond(gra, side="CH2"):
    """searches for cyclopentadienone-like or fulvene-like structures
    side (str, optional): side group to search for. Defaults to 'CH2'.
    """
    c5_dbl_grps = ()

    # get 5-memebered rings with at least two double bonds
    # need all carbon atoms to be sp2
    cpd_rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=0)
    # all atoms in ring have to be carbons
    atm_symb_dct = atom_symbols(gra)
    # exclude ring if it has radicals in it
    all_rad_keys = radical_atom_keys(gra)
    for cpd_rng in cpd_rings:
        if not all(atm_symb_dct[atm] == "C" for atm in cpd_rng):
            continue
        if any(atm in all_rad_keys for atm in cpd_rng):
            continue
        for atm_rng in cpd_rng:
            sub_atm = []
            if side == "O":
                # check that first atom of lateral substituent is an oxygen
                sub_atm = neighbors_of_type(gra, atm_rng, "O")
            elif side == "CH2":
                sub_atm = [
                    natm
                    for natm in neighbors_of_type(gra, atm_rng, "C")
                    if len(neighbors_of_type(gra, natm, "H")) == 2
                ]
            if len(sub_atm) > 0:
                c5_dbl_grps += (cpd_rng + (sub_atm[0],),)
    return c5_dbl_grps


def cyclopentadienone_groups(gra):
    """Determine location of cyclopentadienone-like groups as keys of heavy atoms
       cpd rings with all sp2 carbons and first atom of one lateral group is an oxygen
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    cpdo_grps = C5_dbl_bond(gra, side="O")

    return cpdo_grps


def fulvene_groups(gra):
    """Determine location of fulvalene-like groups as keys of heavy atoms
       cpd rings with all sp2 carbons and first atom of
       one lateral group is an sp2 carbon

    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    flvl_grps = C5_dbl_bond(gra, side="CH2")

    return flvl_grps

def _peri_five_ring_sites(gra, rings, filterlst=(), closed_shell=True):
    """
    Five-membered carbon rings with three consecutive atoms in two
    different aromatic rings (peri-fusion) and two non-aromatic atoms.

    :param gra: molecular graph (kekule, explicit)
    :param rings: candidate 5-rings, from ring_by_size_and_hyb
    :param filterlst: groups whose atoms must be excluded
    :rtype: list[tuple[tuple[int], int]]  (site, order of the bond between
        the two non-aromatic atoms); the site is ordered along the ring:
        (aromatic end, aromatic middle, aromatic end, non-arom, non-arom)
    :param closed_shell: if True, reject rings that contain a radical atom
        (in the kekule structure of gra)
    ...
    """
    atms, bnds = gra[0], gra[1]
    arom_rngs = aromatic_groups(gra)
    arom_atms = set(itertools.chain(*arom_rngs))
    excl_atms = set(itertools.chain(*filterlst))
    rad_atms = (
                set(radical_atom_keys(gra)) if closed_shell else set())

    def _bonded(i, j):
        return frozenset({i, j}) in bnds

    sites = []
    for rng in rings:
        if set(rng) & (excl_atms | rad_atms) or any(
            atms[k][0] != "C" for k in rng
        ):
            continue
    sites = []
    for rng in rings:
        if set(rng) & excl_atms or any(atms[k][0] != "C" for k in rng):
            continue
        arom = [k for k in rng if k in arom_atms]
        other = [k for k in rng if k not in arom_atms]
        # 3 aromatic atoms + 2 adjacent non-aromatic atoms
        if len(arom) != 3 or len(other) != 2 or not _bonded(*other):
            continue
        # the middle aromatic atom is bonded to the two others
        mids = [
            k for k in arom if all(_bonded(k, o) for o in arom if o != k)]
        if len(mids) != 1:
            continue
        mid = mids[0]
        e1, e2 = (k for k in arom if k != mid)
        # each aromatic side lies in an aromatic ring, in two different ones
        rings_a = [r for r in arom_rngs if mid in r and e1 in r]
        rings_b = [r for r in arom_rngs if mid in r and e2 in r]
        if not any(set(a) != set(b) for a in rings_a for b in rings_b):
            continue
        # order the non-aromatic atoms along the ring
        n1 = next((o for o in other if _bonded(o, e1)), None)
        if n1 is None:
            continue
        n2 = next(o for o in other if o != n1)
        if not _bonded(n2, e2):
            continue
        order = bnds[frozenset({n1, n2})][0]
        sites.append(((e1, mid, e2, n2, n1), order))

    return sites


def acenaphthylene_groups(gra, filterlst=()):
    """Five-membered ring peri-fused to aromatics, with a C=C on the
    non-aromatic side (all 5 atoms sp2): acenaphthylene-type.

    :rtype: tuple[tuple[int]]  (5 ring atoms along the ring)
    """
    rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=0)
    return tuple(
        site for site, order in _peri_five_ring_sites(gra, rings, filterlst)
        if order == 2
    )


def acenaphthene_groups(gra, filterlst=()):
    """Five-membered ring peri-fused to aromatics, with a C-C on the
    non-aromatic side (3 sp2 atoms): acenaphthene-type.

    :rtype: tuple[tuple[int]]  (5 ring atoms along the ring)
    """
    rings = ring_by_size_and_hyb(gra, hyb=2, ring_size=5, accept_notspX=2)
    return tuple(
        site for site, order in _peri_five_ring_sites(gra, rings, filterlst)
        if order == 1
    )

def _peri_five_rings(gra, filterlst=()):
    """Five-membered carbon rings with three consecutive atoms in two
    different six-membered sp2-like carbon rings (peri-fusion), found from
    the connectivity only (independent of the kekule form).

    A six-membered ring is sp2-like if it is all carbon and every atom has
    at most 3 neighbours in the explicit graph.

    :param gra: molecular graph (explicit)
    :param filterlst: groups whose atoms must be excluded
    :rtype: list[tuple[int]]  (aromatic end, aromatic middle, aromatic end,
        bridge atom, bridge atom) ordered along the ring
    """
    atms, bnds = gra[0], gra[1]
    neigh_dct = atoms_neighbor_atom_keys(gra)
    excl_atms = set(itertools.chain(*filterlst))
    all_rings = rings_atom_keys(gra)

    c6_rings = [
        frozenset(rng) for rng in all_rings
        if len(rng) == 6
        and all(atms[k][0] == "C" and len(neigh_dct[k]) <= 3 for k in rng)
    ]
    c6_atms = set().union(*c6_rings) if c6_rings else set()

    def _bonded(i, j):
        return frozenset({i, j}) in bnds

    sites = []
    for rng in all_rings:
        if (
            len(rng) != 5
            or set(rng) & excl_atms
            or any(atms[k][0] != "C" for k in rng)
        ):
            continue
        arom = [k for k in rng if k in c6_atms]
        other = [k for k in rng if k not in c6_atms]
        if len(arom) != 3 or len(other) != 2 or not _bonded(*other):
            continue
        # the middle aromatic atom is bonded to the two others
        mids = [
            k for k in arom if all(_bonded(k, o) for o in arom if o != k)]
        if len(mids) != 1:
            continue
        mid = mids[0]
        e1, e2 = (k for k in arom if k != mid)
        # each side lies in a six-membered ring, in two different ones
        rings_a = [r for r in c6_rings if mid in r and e1 in r]
        rings_b = [r for r in c6_rings if mid in r and e2 in r]
        if not any(a != b for a in rings_a for b in rings_b):
            continue
        # order the bridge atoms along the ring
        n1 = next((o for o in other if _bonded(o, e1)), None)
        if n1 is None:
            continue
        n2 = next(o for o in other if o != n1)
        if not _bonded(n2, e2):
            continue
        sites.append((e1, mid, e2, n2, n1))

    return sites


def acenaphthenyl_groups(gra, filterlst=()):
    """Acenaphthenyl radical: peri-fused five-membered ring with a CH•
    (3 neighbours, radical) next to a saturated bridge carbon (4 neighbours).
    Resonance stabilised (benzylic).

    :param gra: molecular graph (explicit)
    :rtype: tuple[tuple[int]]  (5 ring atoms along the ring; the last two
        are the bridge atoms)
    """
    neigh_dct = atoms_neighbor_atom_keys(gra)
    rad_atms = set(radical_atom_keys(gra))

    grps = ()
    for site in _peri_five_rings(gra, filterlst):
        bridge = site[3:]
        if sorted(len(neigh_dct[k]) for k in bridge) != [3, 4]:
            continue
        (sp2_c,) = [k for k in bridge if len(neigh_dct[k]) == 3]
        if sp2_c in rad_atms:
            grps += (site,)

    return grps


def acenaphthylenyl_groups(gra, filterlst=()):
    """Acenaphthylenyl radical: peri-fused five-membered ring with a
    sigma radical on the C=C bridge (both bridge atoms have at most 3
    neighbours, one of them is a radical). Not resonance stabilised.

    :param gra: molecular graph (explicit)
    :rtype: tuple[tuple[int]]  (5 ring atoms along the ring; the last two
        are the bridge atoms)
    """
    neigh_dct = atoms_neighbor_atom_keys(gra)
    rad_atms = set(radical_atom_keys(gra))

    grps = ()
    for site in _peri_five_rings(gra, filterlst):
        bridge = site[3:]
        if any(len(neigh_dct[k]) > 3 for k in bridge):
            continue
        if any(k in rad_atms for k in bridge):
            grps += (site,)

    return grps

def phenoxy_groups(gra):
    """Determine location of phenoxy groups as keys of heavy atoms
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    # multiple kekules to check for resonance
    all_bd_ords = kekules_bond_orders_collated(gra)
    # get sp2 rings
    arom_grps = aromatic_groups(gra)
    # check that the lateral group is a O
    # AND that it can resonate on the bond with the ring
    phoxy_grps = resonant_oxygens(gra, arom_grps, all_bd_ords)

    return phoxy_grps

def phenylhydroperoxy_groups(gra, filterlst=()):
    """Determine the location of aryl hydroperoxide groups: an aromatic
    carbon bonded to O-O-H (no radical in the group). Each site is the ring
    atoms, starting from the carbon bonded to the oxygen, followed by the
    three atoms of the group:
    (ring C (bonded to O), ring C, ..., ring C, O, O, H).

    :param gra: molecular graph (explicit)
    :type gra: molecular graph data structure
    :param filterlst: groups whose atoms must be excluded
    :rtype: tuple(tuple(int))
    """
    arom_rngs = aromatic_groups(gra)
    excl_atms = set(itertools.chain(*filterlst))

    # O1-O2-H chains: map (O1, O2) -> H
    ooh_dct = {
        (o1_idx, o2_idx): h_idx
        for o1_idx, o2_idx, h_idx in two_bond_idxs(
            gra, symb1="O", cent="O", symb2="H"
        )
    }

    grps = ()
    for c_idx, o1_idx, o2_idx in two_bond_idxs(
        gra, symb1="C", cent="O", symb2="O"
    ):
        h_idx = ooh_dct.get((o1_idx, o2_idx))
        if h_idx is None:
            continue
        for rng in arom_rngs:
            if c_idx not in rng:
                continue
            # rotate the ring so that it starts at the carbon bonded to O
            k = rng.index(c_idx)
            rng_ordered = tuple(rng[k:] + rng[:k])
            site = rng_ordered + (o1_idx, o2_idx, h_idx)
            if not set(site) & excl_atms:
                grps += (site,)
            break  # one ring per site

    return grps

def benzyloxy_groups(gra, filterlst=()):
    """Determine the location of benzyloxy groups: an aromatic ring bonded
    to a carbon C1 that is bonded to a radical oxygen, i.e. *-A1-C1-O•.
    Each site is the ring atoms, starting from the carbon bonded to C1,
    followed by C1 and the radical oxygen:
    (ring C (bonded to C1), ring C, ..., ring C, C1, O•).

    :param gra: molecular graph (explicit)
    :type gra: molecular graph data structure
    :param filterlst: groups whose atoms must be excluded
    :rtype: tuple(tuple(int))
    """
    arom_rngs = aromatic_groups(gra)
    arom_atms = set(itertools.chain(*arom_rngs))
    excl_atms = set(itertools.chain(*filterlst))
    rad_idxs = radical_atom_keys(gra)
    neigh_dct = atoms_neighbor_atom_keys(gra)
    symb_dct = atom_symbols(gra)

    grps = ()
    for o_idx in sorted(rad_idxs):
        if symb_dct[o_idx] != "O":
            continue
        for c1_idx in sorted(neigh_dct[o_idx]):
            # C1: carbon outside the ring, bonded to the radical O
            if symb_dct[c1_idx] != "C" or c1_idx in arom_atms:
                continue
            # only CH2: C1 has exactly the ring C, the O and two H
            if sorted(symb_dct[n] for n in neigh_dct[c1_idx]) != ["C", "H", "H", "O"]:
                continue
            # ring carbons bonded to C1
            # ring carbons bonded to C1 (more than one if C1 has two aryls)
            for c_ar in sorted(neigh_dct[c1_idx]):
                if c_ar not in arom_atms:
                    continue
                for rng in arom_rngs:
                    if c_ar not in rng:
                        continue
                    # rotate the ring so that it starts at the carbon bonded to C1
                    k = rng.index(c_ar)
                    site = tuple(rng[k:] + rng[:k]) + (c1_idx, o_idx)
                    if not set(site) & excl_atms:
                        grps += (site,)
                    break  # one ring per ring carbon

    return grps

def phenylperoxy_groups(gra, filterlst=()):
    """Determine the location of arylperoxy groups: an aromatic ring whose
    carbon is bonded to O-O•. Each site is the ring atoms, starting from
    the carbon bonded to the oxygen, followed by the two oxygens:
    (ring C (bonded to O), ring C, ..., ring C, O, O•).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :param filterlst: groups whose atoms must be excluded
    :rtype: tuple(tuple(int))
    """
    arom_rngs = aromatic_groups(gra)
    excl_atms = set(itertools.chain(*filterlst))
    rad_idxs = radical_atom_keys(gra)

    grps = ()
    for c_idx, o1_idx, o2_idx in two_bond_idxs(
        gra, symb1="C", cent="O", symb2="O"
    ):
        if o2_idx not in rad_idxs:
            continue
        for rng in arom_rngs:
            if c_idx not in rng:
                continue
            # rotate the ring so that it starts at the carbon bonded to O
            k = rng.index(c_idx)
            rng_ordered = tuple(rng[k:] + rng[:k])
            site = rng_ordered + (o1_idx, o2_idx)
            if not set(site) & excl_atms:
                grps += (site,)
            break  # one ring per site

    return grps

def benzylperoxy_groups(gra, filterlst=()):
    """Determine the location of benzylperoxy groups: an aromatic ring bonded
    to a carbon C1 that is bonded to O1-O2•, i.e. *-A1-C1-O1-O2•.
    Each site is the ring atoms, starting from the carbon bonded to C1,
    followed by C1, O1 and the radical oxygen O2:
    (ring C (bonded to C1), ring C, ..., ring C, C1, O1, O2•).

    :param gra: molecular graph (explicit)
    :type gra: molecular graph data structure
    :param filterlst: groups whose atoms must be excluded
    :rtype: tuple(tuple(int))
    """
    arom_rngs = aromatic_groups(gra)
    arom_atms = set(itertools.chain(*arom_rngs))
    excl_atms = set(itertools.chain(*filterlst))
    rad_idxs = radical_atom_keys(gra)
    neigh_dct = atoms_neighbor_atom_keys(gra)
    symb_dct = atom_symbols(gra)

    grps = ()
    for o2_idx in sorted(rad_idxs):
        if symb_dct[o2_idx] != "O":
            continue
        # O1: oxygen bonded to the radical oxygen
        for o1_idx in sorted(neigh_dct[o2_idx]):
            if symb_dct[o1_idx] != "O":
                continue
            # C1: carbon outside the ring, bonded to O1
            for c1_idx in sorted(neigh_dct[o1_idx]):
                if symb_dct[c1_idx] != "C" or c1_idx in arom_atms:
                    continue
                # only CH2: C1 has exactly the ring C, O1 and two H
                neigh_symbs = sorted(symb_dct[n] for n in neigh_dct[c1_idx])
                if neigh_symbs != ["C", "H", "H", "O"]:
                    continue
                # ring carbons bonded to C1
                for c_ar in sorted(neigh_dct[c1_idx]):
                    if c_ar not in arom_atms:
                        continue
                    for rng in arom_rngs:
                        if c_ar not in rng:
                            continue
                        # rotate the ring so that it starts at the carbon bonded to C1
                        k = rng.index(c_ar)
                        site = tuple(rng[k:] + rng[:k]) + (c1_idx, o1_idx, o2_idx)
                        if not set(site) & excl_atms:
                            grps += (site,)
                        break  # one ring per ring carbon

    return grps

def _atom_valences(gra):
    """Valence of each atom: sum of bond orders + implicit hydrogens."""
    atms, bnds = gra[0], gra[1]
    val = {k: (atms[k][1] or 0) for k in atms}
    for bnd, (order, _) in bnds.items():
        for k in bnd:
            val[k] += order
    return val


def _naphthalene_cores(gra, filterlst=(), isolated=False):
    """Find the 10-carbon naphthalene cores: two fused six-membered
    all-carbon rings sharing one bond, where every core atom has exactly
    one C=C double bond inside the core (kekule graph).

    :param gra: molecular graph (kekule)
    :param filterlst: groups whose atoms must be excluded
    :param isolated: if True, reject cores fused to any other ring
    :rtype: tuple[frozenset[int]]
    """
    atms, bnds = gra[0], gra[1]
    excl_atms = set(itertools.chain(*filterlst))
    all_rings = rings_atom_keys(gra)

    dbl = {k: set() for k in atms}
    for bnd, (order, _) in bnds.items():
        if order == 2:
            i, j = tuple(bnd)
            dbl[i].add(j)
            dbl[j].add(i)

    c6_rings = [
        frozenset(rng)
        for rng in all_rings
        if len(rng) == 6 and all(atms[k][0] == "C" for k in rng)
    ]

    cores = []
    for rng_a, rng_b in itertools.combinations(c6_rings, 2):
        core = rng_a | rng_b
        # fused through exactly one bond: 2 shared atoms, 10 atoms in total
        if len(rng_a & rng_b) != 2 or len(core) != 10:
            continue
        if core & excl_atms:
            continue
        # every core atom has exactly one double bond to another core atom
        if any(len(dbl[k] & core) != 1 for k in core):
            continue
        # no other ring fused to the core
        if isolated and any(
            set(r) & core and not set(r) <= core for r in all_rings
        ):
            continue
        if core not in cores:
            cores.append(core)

    return tuple(cores)


def naphthalene_groups(gra, filterlst=(), isolated=False):
    """Naphthalene groups: no radical on the ring atoms.

    :rtype: tuple[tuple[int]]  (the 10 ring atoms, sorted)
    """
    val = _atom_valences(gra)
    return tuple(sorted(
        tuple(sorted(core))
        for core in _naphthalene_cores(gra, filterlst, isolated)
        if (all(val[k] == 4 for k in core) and not is_radical_species(gra))
    ))


def naphthyl_groups(gra, filterlst=(), isolated=False):
    """Naphthyl groups: the radical (valence 3) is on one ring atom.

    :rtype: tuple[tuple[int]]  (radical carbon first, then the other 9
        ring atoms, sorted)
    """
    val = _atom_valences(gra)
    grps = ()
    for core in _naphthalene_cores(gra, filterlst, isolated):
        rads = [k for k in core if val[k] == 3]
        if len(rads) != 1 or any(val[k] != 4 for k in core - set(rads)):
            continue
        (rad,) = rads
        grps += ((rad,) + tuple(sorted(core - {rad})),)

    return tuple(sorted(grps))



def aromatic_groups(gra):
    """Determine location of aromatic groups as keys of heavy atoms
    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    rtype: tuple(tuple) with non-H keys
    """
    arom_grps = ring_by_size_and_hyb(gra, hyb=2, ring_size=6)

    return arom_grps


def thiol_groups(gra):
    """Determine the location of thiol groups. The locations are
    specified as tuple-of-tuple of idxs indicating the C-S-H atoms
    of the group: (C-idx, S-idx, H-idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """
    return two_bond_idxs(gra, symb1="C", cent="S", symb2="H")


def ring_by_size_and_hyb(gra, hyb=2, ring_size=6, accept_notspX=0):
    """Determine location of rings with atoms with h
        hybridization hyb, of size ring_size, with up to accept_notspX
        atoms with "wrong" hybridization

    Args:
    param gra: molecular graph (kekule)
    type gra: tuple(dct)
    param hyb: desired hybridization of the atoms in the ring
    type hyb: int
    param ring_size: N of atoms in the ring
    type ring_size: int
    param accept_notspX: how many atoms with undesired hybridization are accepted?
    type accept_notspX: int
    rtype: tuple(tuple) with non-H keys
    """
    rng_keys_lst = rings_atom_keys(gra)
    hyb_dct = atom_hybridizations_from_kekule(gra)
    ring_grps = ()
    for rng_keys in rng_keys_lst:
        if len(rng_keys) == ring_size and sum(hyb_dct[k] == hyb for k in rng_keys) >= (
            ring_size - accept_notspX
        ):
            ring_grps += (rng_keys,)

    return ring_grps


def ring_substituents(gra):
    """Determine substituent groups on a ring
    to produce a graph of graphs where the top level
    key of a ring_gra is the order of the atm keys
    that define the ring
    aka (a1, a2, a3, a4, a5, a6) a1 is the 0th position of the ring
    so a3-a5 have a 1-3 interaction.  The nested dictionary has
    atm key: tuple of groups

    (a1, a2, a3, a4, a5, a6): {
        a1: (group1, )
        a2: (group1, group2, )
        a3: ()
        a4: ()
        a5: ()
        a6: (group1,)
    }
    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(int)
    """
    rngs_subst_gras = {}
    rngs_atm_keys = rings_atom_keys(gra)
    func_grp_dct = functional_group_dct(gra)  # find all possible functional groups
    atm_symb_dct = atom_symbols(gra)
    ngb_atms_dct = atoms_neighbor_atom_keys(gra)
    for rng_keys in rngs_atm_keys:
        rngs_subst_gras[rng_keys] = {}
        for atm in rng_keys:
            groups = ()
            sub_atms = [natm for natm in ngb_atms_dct[atm] if natm not in rng_keys]
            for satm in sub_atms:
                if atm_symb_dct[satm] == "H":
                    continue
                idented = False
                for grp, grp_idx_lst in func_grp_dct.items():
                    for idx_lst in grp_idx_lst:
                        if (
                            satm in idx_lst and atm
                        ):  # if substituent is in the identified group: add
                            if grp == FunctionalGroup.HALIDE:
                                groups += (atm_symb_dct[satm],)
                            else:
                                groups += (grp,)
                            idented = True
                            break
                    if idented:
                        break
                if not idented:
                    groups += (atm_symb_dct[satm] + "-chain",)
            rngs_subst_gras[rng_keys][atm] = groups
    return rngs_subst_gras


# # helper functions

def _carbon_chain_sites(gra, orders, allowed):
    """Find the simple carbon paths whose consecutive bond orders are
    `orders`, using only the atoms in `allowed`.

    :rtype: list[tuple[int]]  (atoms in the order of the pattern)
    """
    nbrs = {k: [] for k in allowed}
    for bnd, (order, _) in gra[1].items():
        i, j = tuple(bnd)
        if i in allowed and j in allowed:
            nbrs[i].append((j, order))
            nbrs[j].append((i, order))

    found = {}

    def _walk(path):
        if len(path) == len(orders) + 1:
            key = frozenset(path)
            # symmetric patterns are found in both directions: keep one
            found[key] = min(found.get(key, tuple(path)), tuple(path))
            return
        for nxt, order in nbrs[path[-1]]:
            if order == orders[len(path) - 1] and nxt not in path:
                _walk(path + [nxt])

    for start in nbrs:
        _walk([start])

    return sorted(found.values())

def adjacent_grps(gra, grps1, grps2):
    """check if grp1 and grp2 are adjacent
    by detecting an atom in common
    return grps of bonded atoms without redundancy
    """
    heavy_atms = list(implicit(gra)[0].keys())  # keep only heavy atoms
    grps = ()
    if len(grps1) > 0 and len(grps2) > 0:
        for grp1 in grps1:
            grp1 = tuple(atm for atm in grp1 if atm in heavy_atms)
            for grp2 in grps2:
                grp2 = tuple(atm for atm in grp2 if atm in heavy_atms)
                if len(tuple(set(grp1).intersection(grp2))) > 0 and grp1 != grp2:
                    grpadd = tuple(set(grp1 + grp2))
                    if grpadd not in grps:
                        grps += (grpadd,)

    return grps


def resonant_oxygens(gra, grps, all_bd_ords):
    """find lateral oxygens resonant with the grps
    gra: species graph
    grps: groups to be checked for oxygen resonance
    all_bd_ords: bond orders for all kekule structures
    """
    res_grps = ()
    for grp in grps:
        for atm in grp:
            sub_atm = list(neighbors_of_type(gra, atm, "O"))
            if len(sub_atm) > 0:
                bd_ords = all_bd_ords[frozenset({atm, sub_atm[0]})]
                if 1 in bd_ords and 2 in bd_ords:
                    # can be of both order 1 and 2: resonant
                    res_grps += (grp + (sub_atm[0],),)
                    # add atom to the aromatic group
                    # # => this will define the phenoxy group
    return res_grps


def bonds_of_type(gra, symb1, symb2, mbond=1):
    """Determine the indices of all a specific bond
    specified by atom type and bond order.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :param symb1: symbol of atom 1 in the bond
    :type symb1: str
    :param symb2: symbol of atom 2 in the bond
    :type symb2: str
    :param mbond: bond order of desired bond type
    :type mbond: int
    :rtype: tuple(int)
    """

    # Get the dict that relates atom indices to symbols
    idx_symb_dct = atom_symbols(gra)

    # Loop over all the bonds and build a list of ones that match
    _bonds_of_type = tuple()

    _bonds = bonds_of_order(gra, mbond=mbond)
    for bond in _bonds:
        idx1, idx2 = bond
        _symb1, _symb2 = idx_symb_dct[idx1], idx_symb_dct[idx2]
        if (_symb1, _symb2) == (symb1, symb2):
            _bonds_of_type += ((idx1, idx2),)
        elif (_symb1, _symb2) == (symb2, symb1):
            _bonds_of_type += ((idx2, idx1),)

    return _bonds_of_type


def bonds_of_order(gra, mbond=1):
    """Determine the indices of all bonds in a molecule with
    the specified bond order.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :param mbond: bond order of desired bond type
    :type mbond: int
    """

    bond_order_dct = bond_orders(gra)

    mbond_idxs = tuple()
    for bond, order in bond_order_dct.items():
        if order == mbond:
            bnd1, bnd2 = bond
            mbond_idxs += ((bnd1, bnd2),)

    return mbond_idxs


def two_bond_idxs(gra, symb1, cent, symb2, allow_cent_conn=False):
    """Determine the triplet of indices of atoms of specified
    types that are connected in a chain by two bonds:
    (symb1_idx, cent_idx, symb2_idx).

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :param symb1: symbol of atom at one end of chain
    :type symb1: str
    :param cent: symbol of atom in the middle of a chain
    :type cent: str
    :param symb2: symbol of atom at other end of chain
    :type symb2: str
    """

    grps = tuple()

    neigh_dct = atoms_neighbor_atom_keys(gra)
    idx_symb_dct = atom_symbols(gra)
    symb_idx_dct = atom_symbol_keys(gra)

    cent_idxs = symb_idx_dct.get(cent, tuple())
    for cent_idx in cent_idxs:
        grp_idxs = None
        neighs = tuple(neigh_dct[cent_idx])
        neigh_symbs = _atom_idx_to_symb(neighs, idx_symb_dct)
        if neigh_symbs == (symb1, symb2):
            grp_idxs = (neighs[0], cent_idx, neighs[1])
        elif neigh_symbs == (symb2, symb1):
            grp_idxs = (neighs[1], cent_idx, neighs[0])
        elif allow_cent_conn and symb1 in neigh_symbs and symb2 in neigh_symbs:
            idx_1 = None
            idx_2 = None
            for idx in neighs:
                if idx_symb_dct[idx] == symb1 and idx_1 is None:
                    idx_1 = idx
                elif idx_symb_dct[idx] == symb2:
                    idx_2 = idx
            if idx_1 is not None and idx_2 is not None:
                grp_idxs = (idx_1, cent_idx, idx_2)
        else:
            grp_idxs = None

        if grp_idxs is not None:
            grps += ((grp_idxs),)

    return grps


def neighbors_of_type(gra, aidx, symb):
    """For a given atom, determine the indices of all the atoms
    which neighbor it that are of the type specified.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :param aidx: index of atom for which to find neighbors
    :type aidx: int
    :param symb: symbols of desired atom types for neighbors
    :type symb: str
    """

    idx_symb_dct = atom_symbols(gra)
    neighs = atoms_neighbor_atom_keys(gra)[aidx]
    neigh_symbs = _atom_idx_to_symb(neighs, idx_symb_dct)

    idxs_of_type = tuple()
    for nidx, nsymb in zip(neighs, neigh_symbs):
        if nsymb == symb:
            idxs_of_type += (nidx,)

    return idxs_of_type


def radicals_of_type(gra, symb):
    """Obtain the keys for atoms of the desired symbol that
    correspond to a radical site.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :param symb: symbols of desired radical sites
    :type symb: str
    """

    idx_symb_dct = atom_symbols(gra)

    rad_keys = ()
    for rad in radical_atom_keys(gra, sing_res=True):
        if idx_symb_dct[rad] == symb:
            rad_keys += (rad,)

    return rad_keys


def radical_dissociation_products(gra, pgra1):
    """For a given species, determine the products of a dissociation
    occuring around a radical site. We assume one of the
    dissociation products is known, and we attempt to find the
    corresponding product.

    Currently, we assume that the input pgra1 is appropriately
    stereolabeled.

    :param gra: species undergoing dissociation
    :type gra: automol.graph object
    :param pgra1: one of the known products of dissociation
    :type pgra1: automol.graph object
    :rtype: tuple(automol.graph.object)
    """

    gra = ts_reactants_graph_without_stereo(gra)

    # Attempt to find a graph of product corresponding to pgra1
    pgra2 = None
    for rad in radical_atom_keys(gra, sing_res=True):
        for adj in atoms_neighbor_atom_keys(gra)[rad]:
            for group in branches(gra, adj, stereo=False):
                if isomorphism(group, pgra1, backbone_only=True):
                    pgra2 = remove_atoms(gra, atom_keys(group), stereo=False)
                    if bond_keys(group) in pgra2:
                        pgra2 = remove_bonds(pgra2, bond_keys(group))

    # If pgra2 is ID'd, rebuild the two product graphs with stereo labels
    if pgra2 is not None:
        keys2 = atom_keys(pgra2)
        idx_gra = to_local_stereo(gra)
        idx_pgra2 = subgraph(idx_gra, keys2, stereo=True)
        pgra2 = from_local_stereo(idx_pgra2)

    return pgra1, pgra2


def possible_radical_dissociation_sources(prd_gras):
    """Given product graphs, determine possible radical dissociation sources that could
    have produced them, if any.

    :param gras: Product graphs
    :return: Product graphs, with combined unstable product, if any
    """
    oh_gra0 = from_data({0: "O", 1: "H"}, [(0, 1)])

    prd_gras0 = []
    oh_gra = None
    oh_key = None
    for gra in prd_gras:
        map_dct = isomorphism(oh_gra0, gra, backbone_only=True)
        if map_dct and not oh_gra:
            oh_gra = gra
            oh_key = map_dct.get(0, None)
        else:
            prd_gras0.append(gra)

    prds_gras = []
    for idx, src_gra in enumerate(prd_gras0):
        prd_gras = prd_gras0.copy()
        co_bonds = bonds_of_type(kekule(src_gra), symb1="C", symb2="O", mbond=2)
        for _, co_key in co_bonds:
            oo_bkey = frozenset({oh_key, co_key})
            src_gra = union(src_gra, oh_gra)
            src_gra = add_bonds(src_gra, [oo_bkey], ord_dct={oo_bkey: 0.8})
            prd_gras[idx] = src_gra
            prds_gras.append(prd_gras)

    return prds_gras


# helpers
def _unique_atoms(gra):
    """Determine the symbols of unique atom types.

    :param gra: molecular graph
    :type gra: molecular graph data structure
    :rtype: tuple(str)
    """

    symb_idx_dct = atom_symbol_keys(gra)

    return tuple(symb_idx_dct.keys())


def _atom_idx_to_symb(idxs, idx_symb_dct):
    """Convert a list of atom idxs (a1, a2, ..., an)
    to atom symbols
    """
    return tuple(idx_symb_dct[idx] for idx in idxs)


def _bond_idx_to_symb(idxs, idx_symb_dct):
    """Convert a list of bond idxs ((a1, b1), (a2, b2), ..., (an, bn))
    to pairs of atom symbols
    """
    return tuple((idx_symb_dct[idx1], idx_symb_dct[idx2]) for (idx1, idx2) in idxs)


def _filter_idxs(idxs_lst, filterlst=()):
    """Filter out a tuple"""
    filterlst = tuple(itertools.chain(*filterlst))
    filtered_lst = tuple(
        bnd for bnd in idxs_lst if not any(atm in filterlst for atm in bnd)
    )
    return filtered_lst


def _filter_idxs_old(idxs_lst, filterlst=()):
    """Filter out a tuple"""

    filtered_lst = tuple()

    for idxs in idxs_lst:
        if not any(set(idxs) <= set(fidxs) for fidxs in filterlst):
            filtered_lst += (idxs,)

    return filtered_lst
