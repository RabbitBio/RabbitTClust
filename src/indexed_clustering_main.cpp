#include "CLI11.hpp"
#include "indexed_clustering.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <sys/sysinfo.h>
#include <omp.h>

namespace {
std::ofstream outputFile(const std::string& path) {
    std::ofstream output(path);
    if (!output) throw std::runtime_error("cannot create output: " + path);
    output << std::setprecision(17); return output;
}
std::string clean(std::string value) {
    for (char& c : value) if (c=='\t'||c=='\n'||c=='\r') c=' ';
    return value;
}
}

int main(int argc,char** argv) {
    using namespace rabbittclust;
#ifdef RABBIT_STRICT_CLI
    const std::string mode="strict";
    CLI::App app{"clust-strict: indexed local refinement with certified Sketch diameter bounds"};
#else
    const std::string mode="budget";
    CLI::App app{"clust-budget: indexed representative selection without a distance matrix"};
#endif
    ContainmentSccOptions input;
    input.kmer_size=20;input.threads=std::max(1,get_nprocs_conf());input.no_save=true;
    BudgetOptions budget;StrictOptions strict;
    std::string prefix,parents,candidate_list;
    bool disable_size=false,disable_certificates=false;
    bool eager_init=false,fixed_lazy_batch=false,disable_query_reuse=false;
    bool scalar_counting=false,disable_sketch_dedup=false;
    app.add_option("-i,--input",input.input_file,"FASTA/FASTA.GZ, or a list of genome files with -l");
    app.add_flag("-l,--list",input.sketch_by_file,"one genome FASTA path per line");
    app.add_option("--load-sketch,--presketched",input.load_sketch_file,"reuse a native RTCFMH01 cache (header sets k/scaled/seed)");
    app.add_option("--save-sketch",input.save_sketch_file,"save the constructed FracMinHash cache");
    app.add_option("-o,--output",prefix,"output prefix and RabbitTClust cluster file")->required();
    app.add_option("-t,--threads",input.threads,"maximum worker threads");
    app.add_option("-k,--kmer-size",input.kmer_size,"canonical DNA k-mer length, 1..32 (default 20)");
    app.add_option("--scaled",input.scaled,"FracMinHash scale (default 10000)");
    app.add_option("--seed",input.seed,"Sketch hash seed (default 42)");
    app.add_option("-m,--min-length",input.min_length,"minimum input length (default 10000)");
    app.add_flag("--no-size-pruning",disable_size,"disable safe size bounds for matched ablation");
#ifdef RABBIT_STRICT_CLI
    app.add_option("-d,--distance",strict.distance,"maximum within-cluster Mash distance in retained-Sketch space (default .05)");
    app.add_option("--parent-distance",strict.parent_distance,"indexed Greedy parent threshold (default .05)");
    app.add_option("--parents",parents,"reuse RabbitTClust cluster output; paths/names must match the input");
    app.add_option("--greedy-batch",strict.greedy_batch,"exact Greedy query batch size (default 512)");
    app.add_option("--anchor-candidates",strict.anchor_candidates,"local anchor candidates queried through postings (default 4)");
    app.add_option("--order",strict.order,"remaining-member order after fixed anchor: anchor, input, size, random");
    app.add_option("--order-seed",strict.order_seed,"seed for random remaining-member order (default 42)");
    app.add_flag("--no-certificates",disable_certificates,"use exhaustive member checks via postings, for matched ablation");
#else
    app.add_option("-K,--budget",budget.budget,"number of real representatives (default 200)");
    app.add_option("--method",budget.method,"facility, farthest, or random (default facility)");
    app.add_option("--candidates",budget.candidates,"candidate pool for full-population facility objective (0=all inputs, default)");
    app.add_option("--candidate-policy",budget.candidate_policy,"subsampling policy for a limited pool: auto, uniform, mixed, stratified, representatives");
    app.add_option("--candidate-mix",budget.candidate_mix,"fraction of mixed candidates drawn across unlabeled parents, 0..1 (default .5)");
    app.add_option("--candidate-list",candidate_list,"fixed candidate paths (or sequence names), one per line; overrides pool generation");
    app.add_flag("--pool-coverage",budget.pool_coverage,"measure maximum coverage available in the entire candidate pool, reusing initial queries");
    app.add_option("--selection-seed",budget.selection_seed,"representative-selection seed, independent of Sketch seed");
    app.add_option("--balance",budget.balance,"mixture of population and unlabeled parent-group weights, 0..1 (default 0)");
    app.add_option("--parent-distance",budget.parent_distance,"coarse Greedy grouping for balanced weights or grouped candidates (default .05)");
    app.add_option("--greedy-batch",budget.greedy_batch,"exact coarse Greedy query batch size (default 512)");
    app.add_option("--lazy-batch",budget.lazy_batch,"maximum lazy-gain refresh batch (default 128; adaptive 1,4,16,64,128)");
    app.add_flag("--eager-init",eager_init,"score every candidate initially instead of using safe hash-wise gain bounds");
    app.add_flag("--fixed-lazy-batch",fixed_lazy_batch,"disable adaptive lazy batches for paired verification");
    app.add_flag("--no-query-reuse",disable_query_reuse,"repeat accepted-representative queries for paired verification");
    app.add_flag("--scalar-counting",scalar_counting,"disable AVX-512 posting counts for paired verification");
    app.add_flag("--no-sketch-dedup",disable_sketch_dedup,"score identical candidate Sketches separately for paired verification");
    app.add_flag("--progress",budget.progress,"report representative-selection checkpoints to stderr");
#endif
    CLI11_PARSE(app,argc,argv);
    try {
        if (input.input_file.empty()==input.load_sketch_file.empty())
            throw std::invalid_argument("provide exactly one of --input or --load-sketch");
        if (input.threads<1 || input.kmer_size<1 || input.kmer_size>32 || input.scaled<1)
            throw std::invalid_argument("invalid thread count, k-mer length, or scale");
        budget.threads=strict.threads=input.threads;
        budget.size_pruning=strict.size_pruning=!disable_size;
        budget.lazy_initialization=!eager_init;
        budget.adaptive_lazy_batch=!fixed_lazy_batch;
        budget.reuse_queries=!disable_query_reuse;
        budget.vectorized_counting=!scalar_counting;
        budget.deduplicate_candidates=!disable_sketch_dedup;
        strict.certificates=!disable_certificates;
        const double started=omp_get_wtime();
        SketchDataset data;std::string error;
        if (!prepareSketchDataset(input,data,error)) throw std::runtime_error(error);
        if(!candidate_list.empty()) {
            std::ifstream list(candidate_list);
            if(!list) throw std::runtime_error("cannot read candidate list: "+candidate_list);
            std::unordered_map<std::string,uint32_t> ids;
            for(uint32_t i=0;i<data.nodes.size();++i) {
                const auto& node=data.nodes[i];const auto& key=data.by_file ? node.file_name : node.sequence_name;
                if(!ids.emplace(key,i).second) throw std::runtime_error("ambiguous candidate identifier: "+key);
            }
            std::string line;
            while(std::getline(list,line)) {
                if(!line.empty() && line.back()=='\r')line.pop_back();
                if(line.empty())continue;
                const auto found=ids.find(line);
                if(found==ids.end())throw std::runtime_error("candidate absent from Sketch input: "+line);
                budget.candidate_ids.push_back(found->second);
            }
            if(budget.candidate_ids.empty())throw std::runtime_error("empty candidate list");
        }
        IndexedMetrics stats;
        stats["sketch_seconds"]=omp_get_wtime()-started;
        stats["nodes"]=data.nodes.size();stats["kmer_size"]=data.kmer_size;
        stats["scaled"]=data.scaled;stats["sketch_seed"]=data.seed;
        stats["threads"]=input.threads;stats["size_pruning"]=!disable_size;
        stats["loaded_sketch"]=!input.load_sketch_file.empty();
        std::cerr<<"Loaded/constructed "<<data.nodes.size()<<" sketches in "<<stats["sketch_seconds"]<<" seconds\n";
        IndexedPartition partition;std::vector<uint32_t> representatives;
        std::vector<double> assigned_similarity;
        double threshold=-1,output_begin=0;
#ifdef RABBIT_STRICT_CLI
        IndexedPartition supplied;
        if (!parents.empty()) supplied=loadParentClusters(data,parents);
        auto result=indexedStrict(data,strict,parents.empty()?nullptr:&supplied);
        stats.insert(result.metrics.begin(),result.metrics.end());
        stats["distance"]=strict.distance;stats["parent_distance"]=strict.parent_distance;
        stats["certificates"]=strict.certificates;stats["anchor_candidates"]=strict.anchor_candidates;
        stats["order_seed"]=strict.order_seed;
        stats["supplied_parents"]=!parents.empty();
        partition=std::move(result.partition);assigned_similarity=partition.representative_similarity;
        for (const auto& group:partition.groups) representatives.push_back(group.front());
        threshold=strict.distance;output_begin=omp_get_wtime();
        writeIndexedPartition(data,result.parents,prefix+".parents",parents.empty()?strict.parent_distance:-1.);
        auto witnesses=outputFile(prefix+".witnesses.tsv");
        witnesses<<"node_a\tnode_b\tparent\tpath_a\tpath_b\tjaccard\tmash_distance\n";
        for (const auto& w:result.witnesses)
            witnesses<<w.left<<'\t'<<w.right<<'\t'<<w.parent<<'\t'<<clean(data.nodes[w.left].file_name)<<'\t'
                     <<clean(data.nodes[w.right].file_name)<<'\t'<<w.similarity<<'\t'<<mashFromJaccard(w.similarity,data.kmer_size)<<'\n';
#else
        auto result=indexedBudget(data,budget);
        stats.insert(result.metrics.begin(),result.metrics.end());
        stats["balance"]=budget.balance;stats["selection_seed"]=budget.selection_seed;
        stats["lazy_batch"]=budget.lazy_batch;stats["parent_distance"]=budget.parent_distance;
        stats["candidate_mix"]=budget.candidate_mix;stats["pool_coverage"]=budget.pool_coverage;
        stats["adaptive_lazy_batch"]=budget.adaptive_lazy_batch;stats["query_reuse"]=budget.reuse_queries;
        stats["vectorized_counting_requested"]=budget.vectorized_counting;
        stats["candidate_deduplication"]=budget.deduplicate_candidates;
        partition.labels=std::move(result.assignment);partition.groups.resize(result.representatives.size());
        for (uint32_t i=0;i<data.nodes.size();++i) partition.groups[partition.labels[i]].push_back(i);
        representatives=std::move(result.representatives);assigned_similarity=std::move(result.similarity);
        // Native cluster files conventionally put the actual representative first.
        for (uint32_t c=0;c<representatives.size();++c) {
            auto& group=partition.groups[c];
            std::iter_swap(group.begin(),std::find(group.begin(),group.end(),representatives[c]));
        }
        output_begin=omp_get_wtime();
        auto candidates=outputFile(prefix+".candidates.tsv");candidates<<"node_id\tpath\n";
        for (uint32_t id:result.candidates) candidates<<id<<'\t'<<clean(data.nodes[id].file_name)<<'\n';
        auto gains=outputFile(prefix+".gains.tsv");gains<<"selection\tnode_id\tmarginal_gain\n";
        for (uint32_t i=0;i<representatives.size();++i) gains<<i<<'\t'<<representatives[i]<<'\t'<<result.gains[i]<<'\n';
        if(!result.checkpoints.empty()) {
            auto progress=outputFile(prefix+".progress.tsv");
            progress<<"representatives\tselection_seconds\texact_gain_evaluations\tquery_posting_visits\n";
            for(const auto& point:result.checkpoints)
                progress<<point.representatives<<'\t'<<point.seconds<<'\t'<<point.gain_evaluations<<'\t'<<point.posting_visits<<'\n';
        }
        if(!result.pool_similarity.empty()) {
            auto pool=outputFile(prefix+".pool_coverage.tsv");pool<<"node_id\tpool_max_jaccard\tselected_max_jaccard\n";
            for(uint32_t i=0;i<data.nodes.size();++i)
                pool<<i<<'\t'<<result.pool_similarity[i]<<'\t'<<assigned_similarity[i]<<'\n';
        }
#endif
        writeIndexedPartition(data,partition,prefix,threshold);
        {
            auto members=outputFile(prefix+".members.tsv");
            members<<"node_id\tpath\tsequence_name\tcluster\trepresentative_node\tjaccard_distance\tmash_distance\tlength\tsketch_hashes\n";
            for (uint32_t i=0;i<data.nodes.size();++i) {
                const auto& node=data.nodes[i];const uint32_t c=partition.labels[i];
                members<<i<<'\t'<<clean(node.file_name)<<'\t'<<clean(node.sequence_name)<<'\t'<<c<<'\t'
                       <<representatives[c]<<'\t'<<1-assigned_similarity[i]<<'\t'
                       <<mashFromJaccard(assigned_similarity[i],data.kmer_size)<<'\t'
                       <<node.length<<'\t'<<node.hashes.size()<<'\n';
            }
        }
        {
            auto list=outputFile(prefix+".representatives.list");
            auto table=outputFile(prefix+".representatives.tsv");
            table<<"cluster\tnode_id\tpath\tlength\tsketch_hashes\tassigned_members\n";
            for (uint32_t c=0;c<representatives.size();++c) {
                const auto& node=data.nodes[representatives[c]];
                list<<(data.by_file?node.file_name:node.sequence_name)<<'\n';
                table<<c<<'\t'<<representatives[c]<<'\t'<<clean(node.file_name)<<'\t'<<node.length<<'\t'
                     <<node.hashes.size()<<'\t'<<partition.groups[c].size()<<'\n';
            }
        }
        stats["output_seconds"]=omp_get_wtime()-output_begin;
        stats["total_seconds"]=omp_get_wtime()-started;
        auto summary=outputFile(prefix+".summary.tsv");summary<<"metric\tvalue\nmode\t"<<mode<<'\n';
#ifndef RABBIT_STRICT_CLI
        summary<<"method\t"<<budget.method<<'\n';
        summary<<"candidate_policy\t"<<(candidate_list.empty()?budget.candidate_policy:"fixed")<<'\n';
#else
        summary<<"order\t"<<strict.order<<'\n';
#endif
        for (const auto& item:stats) summary<<item.first<<'\t'<<item.second<<'\n';
        std::cerr<<mode<<": "<<partition.groups.size()<<" groups, "<<stats["total_seconds"]<<" seconds; no distance matrix\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr<<"ERROR: "<<error.what()<<'\n';return 1;
    }
}
