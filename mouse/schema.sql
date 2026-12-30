-- SQLite schema from charlesbreeze/eFORGE, database/init_db.pl
CREATE TABLE IF NOT EXISTS assembly (
    assembly_id INTEGER PRIMARY KEY AUTOINCREMENT,
    species_name,
    assembly_name,
    UNIQUE (species_name, assembly_name));

CREATE TABLE IF NOT EXISTS array (
    array_id INTEGER PRIMARY KEY AUTOINCREMENT,
    array_tag UNIQUE,
    array_name UNIQUE,
    species_name);

CREATE TABLE IF NOT EXISTS probe_mapping_info (
    probe_mapping_id INTEGER PRIMARY KEY AUTOINCREMENT,
    array_id INTEGER NOT NULL REFERENCES array(array_id),
    assembly_id INTEGER NOT NULL,
    url,
    UNIQUE (array_id, assembly_id));

CREATE TABLE IF NOT EXISTS probe_mapping (
    probe_mapping_id INTEGER NOT NULL REFERENCES probe_mapping_info(probe_mapping_id),
    probe_id,
    chr_name,
    position INTEGER,
    UNIQUE (probe_mapping_id, probe_id));

CREATE INDEX probe_mapping_idx1 on probe_mapping (position, chr_name);

CREATE TABLE IF NOT EXISTS proxy_filter_info (
    array_id INTEGER NOT NULL REFERENCES array(array_id),
    description,
    UNIQUE(array_id));

CREATE TABLE IF NOT EXISTS proxy_filter (
    array_id INTEGER NOT NULL REFERENCES array(array_id),
    probe_id,
    proxy_probes,
    UNIQUE (array_id, probe_id));

CREATE TABLE IF NOT EXISTS probe_annotation_info (
    array_id INTEGER NOT NULL REFERENCES array(array_id),
    gene_reference_name NOT NULL,
    cgi_reference_name NOT NULL,
    url,
    UNIQUE(array_id));

CREATE TABLE IF NOT EXISTS probe_annotation (
    array_id INTEGER NOT NULL REFERENCES probe_annotation_info(array_id),
    probe_id NOT NULL,
    gene_group,
    cgi_group,
    UNIQUE (array_id, probe_id));

CREATE TABLE IF NOT EXISTS dataset (
    dataset_id INTEGER PRIMARY KEY AUTOINCREMENT,
    dataset_tag UNIQUE,
    dataset_name UNIQUE,
    species_name);

CREATE TABLE IF NOT EXISTS sample (
    dataset_id INTEGER REFERENCES dataset(dataset_id),
    sample_order INTEGER,
    file,
    lab,
    datatype,
    cell,
    tissue,
    shortcell,
    individual,
    acc,
    url);

CREATE TABLE IF NOT EXISTS probe_bitstring (
    array_id INTEGER NOT NULL REFERENCES array(array_id),
    probe_id INTEGER NOT NULL,
    dataset_id INTEGER NOT NULL REFERENCES dataset(dataset_id),
    sum INTEGER,
    bit,
    UNIQUE(array_id,probe_id,dataset_id));
