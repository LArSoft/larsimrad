/// \file  BaseRadioGenHelper.cc
/// \brief Base module for radiogen/decay0gen for sampling etc
/// \author  plasorak@FNAL.GOV
///          June 2020 PLasorak
#pragma once

#include "cetlib/container_algorithms.h"

// Framework includes
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "cetlib/exempt_ptr.h"
#include "cetlib/search_path.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

// lar includes
#include "larcore/Geometry/Geometry.h"
#include "larcoreobj/SummaryData/RunData.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"

// nurandom includes
#include "nurandom/RandomUtils/NuRandomService.h"

// nusimdata, nugen includes
#include "nugen/EventGeneratorBase/evgenbase.h"
#include "nusimdata/SimulationBase/MCParticle.h"
#include "nusimdata/SimulationBase/MCTruth.h"

// root includes
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGenPhaseSpace.h"
#include "TGeoBBox.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMatrix.h"
#include "TGeoNode.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLorentzVector.h"
#include "TMath.h"
#include "TRandom.h"
#include "TVector3.h"

#include "CLHEP/Random/RandFlat.h"
#include "CLHEP/Random/RandPoisson.h"

// C++ includes.
#include <algorithm>
#include <cmath>
#include <iterator>
#include <map>
#include <memory>
#include <regex>
#include <string>
#include <sys/stat.h>
#include <vector>

namespace evgen {
  class clhep_random;
}

namespace evgen {
  class BaseRadioGen : public art::EDProducer {
  public:
    explicit BaseRadioGen(fhicl::ParameterSet const& pset);
    void produce(art::Event& evt);
    void beginRun(art::Run& run);
    void beginJob();
    void endJob();

    virtual void produce_radio(art::Event& evt) = 0;
    virtual void beginRun_radio(art::Run&) {}
    virtual void beginJob_radio() {}
    virtual void endJob_radio() {}

  protected:
    int GetNDecays(double activity_scale = 1.0);
    bool GetGoodPositionTime(TLorentzVector& position);
    TLorentzVector dirCalc(double p, double m);

    void FillHistos(simb::MCParticle& part);
    std::vector<std::string> m_isotope; ///< isotope to simulate.  Example:  "Ar39"

    CLHEP::HepRandomEngine& GetRandomEngine() { return m_engine; }
    int GetNEvents() { return m_nevent; }
    void GetTs(double& T0, double& T1)
    {
      T0 = m_T0;
      T1 = m_T1;
    }
    void GetXs(double& X0, double& X1)
    {
      X0 = m_X0;
      X1 = m_X1;
    }
    void GetYs(double& Y0, double& Y1)
    {
      Y0 = m_Y0;
      Y1 = m_Y1;
    }
    void GetZs(double& Z0, double& Z1)
    {
      Z0 = m_Z0;
      Z1 = m_Z1;
    }

  private:
    void CalculateActiveVolumeFromAllNodes();
    void CalculateActiveVolumeFromXYZ();
    void SimplePDG(int pdg, int& simple, std::string& name);
    void DeclareOutputHistos();
    bool MatchesVolumeAndMaterial(TGeoNode const* node) const;

    // A placement is one instance of a node in the geometry tree, i.e. one path from the world.
    // A TGeoNode inside a volume that is placed several times is shared by all of its copies,
    // so decays are sampled per placement, each with its own world transform.
    struct Placement {
      const TGeoNode* node;
      TGeoHMatrix local_to_world;
      double cumulative_volume;
      double x_min, x_max, y_min, y_max, z_min, z_max; ///< World coordinates
    };
    std::vector<Placement> m_placements{};

    void CollectPlacements(const TGeoNode* mother,
                           TGeoHMatrix const& mother_matrix,
                           const TGeoNode* matching_ancestor,
                           std::map<std::string, size_t>& nested);
    bool FindPlacementBounds(const TGeoNode* node,
                             TGeoHMatrix const& matrix,
                             std::string const& name);
    static void GetWorldBounds(const TGeoNode* node,
                               TGeoHMatrix const& matrix,
                               double& x_min,
                               double& x_max,
                               double& y_min,
                               double& y_max,
                               double& z_min,
                               double& z_max);

    std::string m_material; ///< regex of materials in which to generate the decays.  Example: "LAr"
    std::string m_volume_rand; ///< The volume in which to generate the decays
    std::string m_volume_gen;  ///< The volume in which to generate the decays
    std::regex m_regex_material;
    std::regex m_regex_volume;

    static constexpr double signaling_NaN = std::numeric_limits<double>::signaling_NaN();
    double m_Bq{signaling_NaN}; ///< Radioactivity in Becquerels (decay per sec) per cubic cm.
    double m_rate{
      signaling_NaN}; ///< Radioactivity in Becquerels (decay per sec) use either of this of Bq
    double m_T0{signaling_NaN}; ///< Beginning of time window to simulate in ns
    double m_T1{signaling_NaN}; ///< End of time window to simulate in ns
    double m_X0{signaling_NaN}; ///< Bottom corner x position (cm) in world coordinates
    double m_Y0{signaling_NaN}; ///< Bottom corner y position (cm) in world coordinates
    double m_Z0{signaling_NaN}; ///< Bottom corner z position (cm) in world coordinates
    double m_X1{signaling_NaN}; ///< Top corner x position (cm) in world coordinates
    double m_Y1{signaling_NaN}; ///< Top corner y position (cm) in world coordinates
    double m_Z1{signaling_NaN}; ///< Top corner z position (cm) in world coordinates
    double m_volume_cc{signaling_NaN};

    art::ServiceHandle<geo::Geometry const> m_geo_service;
    TGeoManager* m_geo_manager;

    CLHEP::HepRandomEngine& m_engine;
    CLHEP::RandFlat m_random_flat;
    CLHEP::RandPoisson m_random_poisson;

    bool m_geo_volume_mode{false};
    bool m_rate_mode;
    bool m_volume_rand_present;

    size_t m_max_tries_event;
    size_t m_max_tries_rate_calculation;
    size_t m_target_n_point_rate_calculation;

    std::vector<const TGeoVolume*> m_good_volumes{};
    std::vector<const TGeoMaterial*> m_good_materials{};

    TF1* m_distrib_xpos{nullptr};
    TF1* m_distrib_ypos{nullptr};
    TF1* m_distrib_zpos{nullptr};

    int m_nevent{0};
    std::map<int, TH2D*> m_pos_xy_TH2D{};
    std::map<int, TH2D*> m_pos_xz_TH2D{};
    std::map<int, TH1D*> m_dir_x_TH1D{};
    std::map<int, TH1D*> m_dir_y_TH1D{};
    std::map<int, TH1D*> m_dir_z_TH1D{};
    std::map<int, TH1D*> m_mom_TH1D{};
    std::map<int, TH1D*> m_ke_TH1D{};
    std::map<int, TH1D*> m_time_TH1D{};
    TH1D* m_pdg_TH1D{nullptr};
  };

  inline bool BaseRadioGen::MatchesVolumeAndMaterial(const TGeoNode* node) const
  {
    assert(node != nullptr);
    return cet::search_all(m_good_volumes, node->GetVolume()) and
           cet::search_all(m_good_materials, node->GetMedium()->GetMaterial());
  }

  inline void BaseRadioGen::GetWorldBounds(const TGeoNode* node,
                                           TGeoHMatrix const& matrix,
                                           double& x_min,
                                           double& x_max,
                                           double& y_min,
                                           double& y_max,
                                           double& z_min,
                                           double& z_max)
  {
    // Transform the 8 corners of the shape's bounding box to world coordinates.
    auto const* bbox = static_cast<const TGeoBBox*>(node->GetVolume()->GetShape());
    const double* origin = bbox->GetOrigin();
    double const halfs[3] = {bbox->GetDX(), bbox->GetDY(), bbox->GetDZ()};
    double posmin[3] = {1.0e30, 1.0e30, 1.0e30};
    double posmax[3] = {-1.0e30, -1.0e30, -1.0e30};

    for (int ix = -1; ix <= 1; ix += 2) {
      for (int iy = -1; iy <= 1; iy += 2) {
        for (int iz = -1; iz <= 1; iz += 2) {
          double const local[3] = {
            origin[0] + ix * halfs[0], origin[1] + iy * halfs[1], origin[2] + iz * halfs[2]};
          double master[3];
          matrix.LocalToMaster(local, master);
          for (int j = 0; j < 3; ++j) {
            posmin[j] = std::min(posmin[j], master[j]);
            posmax[j] = std::max(posmax[j], master[j]);
          }
        }
      }
    }

    x_min = posmin[0];
    y_min = posmin[1];
    z_min = posmin[2];
    x_max = posmax[0];
    y_max = posmax[1];
    z_max = posmax[2];
  }

  inline BaseRadioGen::BaseRadioGen(fhicl::ParameterSet const& pset)
    : EDProducer{pset}
    , m_material{pset.get<std::string>("material", ".*")}
    , m_volume_rand{""}
    , m_volume_gen{pset.get<std::string>("volume_gen", ".*")}
    , m_regex_material{(std::regex)m_material}
    , m_regex_volume{(std::regex)m_volume_gen}
    , m_geo_manager(m_geo_service->ROOTGeoManager())
    , m_engine(art::ServiceHandle<rndm::NuRandomService>()->registerAndSeedEngine(
        createEngine(0, "HepJamesRandom", "BaseRadioGen"),
        "HepJamesRandom",
        "BaseRadioGen",
        pset,
        "SeedBaseRadioGen"))
    , m_random_flat{m_engine}
    , m_random_poisson{m_engine}
    , m_rate_mode{pset.has_key("rate")}
    , m_volume_rand_present{pset.has_key("volume_rand")}
    , m_max_tries_event{pset.get<size_t>("max_tries_event", 1'000'000)}
    , m_max_tries_rate_calculation{pset.get<size_t>("max_tries_rate_calculation", 40'000'000)}
    , m_target_n_point_rate_calculation{
        pset.get<size_t>("target_n_point_rate_calculation", 100'000)}
  {
    produces<std::vector<simb::MCTruth>>();
    produces<sumdata::RunData, art::InRun>();

    m_rate_mode = pset.get_if_present<double>("rate", m_rate);
    if (not m_rate_mode) m_Bq = pset.get<double>("BqPercc");

    bool timed_mode = pset.get_if_present<double>("T0", m_T0);
    if (timed_mode) { m_T1 = pset.get<double>("T1"); }
    else {
      auto const clockData =
        art::ServiceHandle<detinfo::DetectorClocksService const>()->DataForJob();
      auto const detProp =
        art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataForJob(clockData);
      int nsample = detProp.NumberTimeSamples();
      m_T0 = -nsample * sampling_rate(clockData);
      m_T1 = -m_T0;
    }

    if (m_material != ".*" || m_volume_gen != ".*") {
      MF_LOG_INFO("BaseRadioGen") << "Calculating the volume of " << m_material
                                  << " and the volume " << m_volume_gen << " in the geometry.\n";

      TObjArray* volumes = m_geo_manager->GetListOfVolumes();
      TList* materials = m_geo_manager->GetListOfMaterials();

      for (int i = 0; i < volumes->GetEntries(); ++i) {
        TGeoVolume* volume = (TGeoVolume*)volumes->At(i);
        std::string volume_name = volume->GetName();
        bool good = std::regex_match(volume_name, m_regex_volume);
        if (good) {

          if (m_volume_gen != ".*") {
            MF_LOG_INFO("BaseRadioGen")
              << "  Volume " << volume_name << " is an accepted volume of "
              << volume->GetShape()->Capacity() << "cm^3.\n";
            if (volume->GetShape()->TestShapeBits(TGeoShape::kGeoBox)) {
              TGeoBBox* box = dynamic_cast<TGeoBBox*>(volume->GetShape());
              if (box)
                MF_LOG_INFO("BaseRadioGen")
                  << "  It is a box of size " << 2. * box->GetDX() << " x " << 2. * box->GetDY()
                  << " x " << 2. * box->GetDZ() << " cm^3\n";
            }
          }

          m_good_volumes.push_back(volume);
        }
      }

      for (int i = 0; i < materials->GetEntries(); ++i) {
        TGeoMaterial* material = (TGeoMaterial*)materials->At(i);
        std::string material_name = material->GetName();
        bool good = std::regex_match(material_name, m_regex_material);
        if (good) m_good_materials.push_back(material);
      }
    }
    MF_LOG_INFO("BaseRadioGen") << m_good_volumes.size() << " volumes correspond to the regex \""
                                << m_volume_gen << "\".\n";
    MF_LOG_INFO("BaseRadioGen") << m_good_materials.size()
                                << " materials correspond to the regex \"" << m_material << "\".\n";

    if (pset.has_key("X0") or pset.has_key("X1") or pset.has_key("Y0") or pset.has_key("Y1") or
        pset.has_key("Z0") or pset.has_key("Z1")) {
      /// If we specified X, Y, Z we will throw with what the user provided
      /// This will throw an error if somebody specifies only one X0.

      m_geo_volume_mode = false;
      m_volume_rand_present = false;

      m_X0 = pset.get<double>("X0");
      m_Y0 = pset.get<double>("Y0");
      m_Z0 = pset.get<double>("Z0");
      m_X1 = pset.get<double>("X1");
      m_Y1 = pset.get<double>("Y1");
      m_Z1 = pset.get<double>("Z1");

      CalculateActiveVolumeFromXYZ();
    }
    else {
      if (pset.get_if_present<std::string>("volume_rand", m_volume_rand)) {
        m_geo_volume_mode = false;
        m_volume_rand_present = true;

        /// If we specified volume_rand we will throw with what the coordinates of the volume
        const TGeoNode* top = gGeoManager->GetTopNode();
        if (not FindPlacementBounds(top, TGeoHMatrix{*top->GetMatrix()}, m_volume_rand))
          throw cet::exception("BaseRadioGen")
            << "Didn't find the volume_rand " << m_volume_rand << " in the geometry.\n";

        CalculateActiveVolumeFromXYZ();
      }
      else {
        /// Else we throw in the whole geometry but only in the nodes who have the specified volume/material
        m_geo_volume_mode = true;
        m_volume_rand_present = false;
        CalculateActiveVolumeFromAllNodes();
      }
    }

    auto rand = CLHEP::RandFlat(m_engine);
    gRandom->SetSeed(rand.fireInt(std::numeric_limits<long>::max()));

    if (pset.has_key("distrib_x"))
      m_distrib_xpos = new TF1("distrib_x", pset.get<std::string>("distrib_x").c_str(), m_X0, m_X1);
    if (pset.has_key("distrib_y"))
      m_distrib_ypos = new TF1("distrib_y", pset.get<std::string>("distrib_y").c_str(), m_Y0, m_Y1);
    if (pset.has_key("distrib_z"))
      m_distrib_zpos = new TF1("distrib_z", pset.get<std::string>("distrib_z").c_str(), m_Z0, m_Z1);
  }

  inline void BaseRadioGen::CalculateActiveVolumeFromAllNodes()
  {
    m_volume_cc = 0;
    const TGeoNode* top = gGeoManager->GetTopNode();
    TGeoHMatrix const top_matrix{*top->GetMatrix()};
    std::map<std::string, size_t> nested; // keeps track of nested matches
    CollectPlacements(top, top_matrix, nullptr, nested);

    MF_LOG_INFO("BaseRadioGen")
      << m_placements.size() << " placements found to satisfy the regexes, with a total volume of "
      << m_volume_cc << " cm^3.\n";

    for (auto const& [daughter_specifier, count] : nested)
      MF_LOG_WARNING("BaseRadioGen")
        << count << " placements of " << daughter_specifier
        << " match the volume and material regexes (\"" << m_volume_gen << "\", \"" << m_material
        << "\"). They are only sampled as part of the outer placement and their volume is not "
           "counted again. Tighten the regexes if this is not intended.\n";

    if (m_placements.empty())
      throw cet::exception("BaseRadioGen")
        << "Didn't find an instance of material " << m_material << " and the volume "
        << m_volume_gen << " in the geometry.\n";
  }

  inline void BaseRadioGen::CollectPlacements(const TGeoNode* mother,
                                              TGeoHMatrix const& mother_matrix,
                                              const TGeoNode* matching_ancestor,
                                              std::map<std::string, size_t>& nested)
  {
    TObjArray* daughters = mother->GetNodes();
    if (!daughters) return;

    TIter next(daughters);
    const TGeoNode* node = nullptr;
    while ((node = (const TGeoNode*)next())) {
      TGeoHMatrix matrix{mother_matrix};
      matrix.Multiply(node->GetMatrix());
      bool const matches = MatchesVolumeAndMaterial(node);
      const TGeoNode* daughters_ancestor = matching_ancestor;

      if (matches and matching_ancestor) {
        // An ancestor of this node is already included in the active volume, do not add it again.
        ++nested[std::string{"volume "} + node->GetVolume()->GetName() + " inside volume " +
                 matching_ancestor->GetVolume()->GetName()];
      }
      else if (matches) {
        m_volume_cc += node->GetVolume()->GetShape()->Capacity();
        Placement placement{node, matrix, m_volume_cc, 0., 0., 0., 0., 0., 0.};
        GetWorldBounds(node,
                       matrix,
                       placement.x_min,
                       placement.x_max,
                       placement.y_min,
                       placement.y_max,
                       placement.z_min,
                       placement.z_max);
        m_placements.push_back(std::move(placement));
        daughters_ancestor = node;
      }

      CollectPlacements(node, matrix, daughters_ancestor, nested);
    }
  }

  inline bool BaseRadioGen::FindPlacementBounds(const TGeoNode* node,
                                                TGeoHMatrix const& matrix,
                                                std::string const& name)
  {
    // Depth-first search for the first placement whose node or volume is called name.
    if (name == node->GetName() or name == node->GetVolume()->GetName()) {
      GetWorldBounds(node, matrix, m_X0, m_X1, m_Y0, m_Y1, m_Z0, m_Z1);
      return true;
    }

    TObjArray* daughters = node->GetNodes();
    if (!daughters) return false;

    TIter next(daughters);
    const TGeoNode* daughter = nullptr;
    while ((daughter = (const TGeoNode*)next())) {
      TGeoHMatrix daughter_matrix{matrix};
      daughter_matrix.Multiply(daughter->GetMatrix());
      if (FindPlacementBounds(daughter, daughter_matrix, name)) return true;
    }
    return false;
  }

  inline void BaseRadioGen::CalculateActiveVolumeFromXYZ()
  {
    m_volume_cc = (m_X1 - m_X0) * (m_Y1 - m_Y0) * (m_Z1 - m_Z0);

    if (m_material != ".*" || m_volume_gen != ".*") {
      MF_LOG_INFO("BaseRadioGen") << "Calculating the proportion of " << m_material
                                  << " and the volume " << m_volume_gen
                                  << " in the specified volume " << m_volume_rand << ".\n";
      size_t nfound = 0;
      size_t ntries = 0;

      double xyz[3];
      TGeoNode* node = nullptr;

      while (nfound < m_target_n_point_rate_calculation and ntries < m_max_tries_rate_calculation) {
        ntries++;
        node = nullptr;
        xyz[0] = m_X0 + (m_X1 - m_X0) * m_random_flat.fire(0, 1.);
        xyz[1] = m_Y0 + (m_Y1 - m_Y0) * m_random_flat.fire(0, 1.);
        xyz[2] = m_Z0 + (m_Z1 - m_Z0) * m_random_flat.fire(0, 1.);
        m_geo_manager->SetCurrentPoint(xyz);
        node = m_geo_manager->FindNode();
        if (!node) continue;
        if (node->IsOverlapping()) continue;

        if (!MatchesVolumeAndMaterial(node)) continue;
        nfound++;
      }

      if (nfound == 0) {
        throw cet::exception("BaseRadioGen")
          << "Didn't find the material " << m_material << " and the volume " << m_volume_gen
          << " in the specified volume " << m_volume_rand << ".\n"
          << "Position of the box:\n"
          << m_X0 << " " << m_X1 << "\n"
          << m_Y0 << " " << m_Y1 << "\n"
          << m_Z0 << " " << m_Z1 << "\n";
      }

      double proportion = (double)nfound / ntries;
      double proportion_error = proportion * sqrt(1. / nfound + 1. / ntries);
      m_volume_cc *= proportion;

      MF_LOG_INFO("BaseRadioGen")
        << "There is " << proportion * 100. << "% (+/- " << proportion_error * 100. << "%) of "
        << m_material << " and " << m_volume_gen << " in the specified volume ("
        << 100. * proportion_error / proportion << "% relat. uncert.).\n"
        << "If the uncertainty is too big, crank up the parameters \"max_tries_rate_calculation\" "
           "(default=40,000,000) and/or \"target_n_point_rate_calculation\" (default=100,000) in "
           "your fhicl.\n\n\n";
    }
  }

  inline void BaseRadioGen::produce(art::Event& evt)
  {
    m_nevent++;
    produce_radio(evt);
  }

  inline void BaseRadioGen::beginRun(art::Run& run)
  {
    art::ServiceHandle<geo::Geometry const> geo;
    run.put(std::make_unique<sumdata::RunData>(m_geo_service->DetectorName()), art::fullRun());
    beginRun_radio(run);
  }

  inline void BaseRadioGen::beginJob()
  {
    if (m_isotope.empty()) {
      throw cet::exception("BaseRadioGen")
        << "m_isotope is empty, you need to fill it yourself in the constructor of your module\n";
    }

    DeclareOutputHistos();
    beginJob_radio();
    m_nevent = 0;
  }

  inline void BaseRadioGen::endJob()
  {
    if (m_nevent) {
      m_pdg_TH1D->Scale(1. / m_nevent);

      for (auto histo : m_pos_xy_TH2D) {
        m_pos_xy_TH2D[histo.first]->Scale(1. / m_nevent);
        m_pos_xz_TH2D[histo.first]->Scale(1. / m_nevent);
        m_dir_x_TH1D[histo.first]->Scale(1. / m_nevent);
        m_dir_y_TH1D[histo.first]->Scale(1. / m_nevent);
        m_dir_z_TH1D[histo.first]->Scale(1. / m_nevent);
        m_mom_TH1D[histo.first]->Scale(1. / m_nevent);
        m_ke_TH1D[histo.first]->Scale(1. / m_nevent);
        m_time_TH1D[histo.first]->Scale(1. / m_nevent);
      }
    }
    endJob_radio();
  }

  inline bool BaseRadioGen::GetGoodPositionTime(TLorentzVector& position)
  {

    /// Deal with the time first
    double time = m_T0 + m_random_flat.fire() * (m_T1 - m_T0);

    if (not m_geo_volume_mode) {
      /// We use all the XYZ that have been set earlier, until we find the correct volume and material

      size_t n_tries = 0;

      double xpos = std::numeric_limits<double>::signaling_NaN();
      double ypos = std::numeric_limits<double>::signaling_NaN();
      double zpos = std::numeric_limits<double>::signaling_NaN();

      while (n_tries++ < m_max_tries_event) {

        if (m_distrib_xpos)
          xpos = m_distrib_xpos->GetRandom(m_X0, m_X1);
        else
          xpos = m_X0 + m_random_flat.fire() * (m_X1 - m_X0);

        if (m_distrib_ypos)
          ypos = m_distrib_ypos->GetRandom(m_Y0, m_Y1);
        else
          ypos = m_Y0 + m_random_flat.fire() * (m_Y1 - m_Y0);

        if (m_distrib_zpos)
          zpos = m_distrib_zpos->GetRandom(m_Z0, m_Z1);
        else
          zpos = m_Z0 + m_random_flat.fire() * (m_Z1 - m_Z0);

        auto node = gGeoManager->FindNode(xpos, ypos, zpos);

        if (MatchesVolumeAndMaterial(node)) break;
      }

      if (std::isnan(xpos) or std::isnan(ypos) or std::isnan(zpos)) {
        MF_LOG_ERROR("BaseRadioGen") << "Error in generation of random position!";
      }

      position.SetXYZT(xpos, ypos, zpos, time);
      return true;
    }
    else {
      /// We use the list of nodes

      if (m_placements.empty() or m_volume_cc == 0)
        MF_LOG_ERROR("BaseRadioGen") << "There is no node to throw events in!";

      double which_vol = m_random_flat.fire() * m_volume_cc;

      // First placement whose cumulative volume exceeds which_vol.
      auto const placement = std::upper_bound(
        m_placements.cbegin(), m_placements.cend(), which_vol, [](double vol, Placement const& pl) {
          return vol < pl.cumulative_volume;
        });
      if (placement == m_placements.cend()) {
        MF_LOG_ERROR("BaseRadioGen") << "No placement found for the sampled volume " << which_vol;
        return false;
      }
      const TGeoShape* shape = placement->node->GetVolume()->GetShape();

      size_t n_tries = 0;

      while (n_tries++ < m_max_tries_event) {
        double xpos = std::numeric_limits<double>::signaling_NaN();
        double ypos = std::numeric_limits<double>::signaling_NaN();
        double zpos = std::numeric_limits<double>::signaling_NaN();

        if (m_distrib_xpos)
          xpos = m_distrib_xpos->GetRandom(placement->x_min, placement->x_max);
        else
          xpos = placement->x_min + m_random_flat.fire() * (placement->x_max - placement->x_min);

        if (m_distrib_ypos)
          ypos = m_distrib_ypos->GetRandom(placement->y_min, placement->y_max);
        else
          ypos = placement->y_min + m_random_flat.fire() * (placement->y_max - placement->y_min);

        if (m_distrib_zpos)
          zpos = m_distrib_zpos->GetRandom(placement->z_min, placement->z_max);
        else
          zpos = placement->z_min + m_random_flat.fire() * (placement->z_max - placement->z_min);

        if (std::isnan(xpos) or std::isnan(ypos) or std::isnan(zpos)) {
          MF_LOG_ERROR("BaseRadioGen") << "Error in generation of random position!";
        }
        position.SetXYZT(xpos, ypos, zpos, time);

        // Accept the position if it is in this placement, daughters included. Node names are not
        // unique across copies of a volume, so this is a geometric test in the placement's frame.
        double const master[3] = {xpos, ypos, zpos};
        double local[3];
        placement->local_to_world.MasterToLocal(master, local);
        if (shape->Contains(local)) return true;
      }
    }

    return false;
  }

  //____________________________________________________________________________
  // Generate radioactive decays per isotope per volume according to the FCL parameters
  inline int BaseRadioGen::GetNDecays(double activity_scale)
  {

    if (m_rate_mode) { return m_random_poisson.fire(activity_scale * m_rate); }
    else {
      double rate = abs(m_Bq * (m_T1 - m_T0) * m_volume_cc / 1.0E9);
      return m_random_poisson.fire(activity_scale * rate);
    }
  }

  inline void BaseRadioGen::DeclareOutputHistos()
  {
    art::ServiceHandle<art::TFileService> tfs;
    auto pdgs = {1000020040, 11, -11, 22, 2112, 2212, 9999};
    m_pdg_TH1D = tfs->make<TH1D>("PDG", ";PDG;n particles/event", pdgs.size(), 0, pdgs.size());

    for (auto pdg : pdgs) {

      std::string part = "";
      int simple_pdg;
      SimplePDG(pdg, simple_pdg, part);
      art::TFileDirectory dir = tfs->mkdir(part.c_str());

      m_pos_xy_TH2D[simple_pdg] =
        dir.make<TH2D>("posXY", ";X [cm];Y [cm]", 100, m_X0, m_X1, 100, m_Y0, m_Y1);
      m_pos_xz_TH2D[simple_pdg] =
        dir.make<TH2D>("posXZ", ";X [cm];Z [cm]", 100, m_X0, m_X1, 100, m_Z0, m_Z1);
      m_dir_x_TH1D[simple_pdg] = dir.make<TH1D>("dirX", ";X momentum projection", 100, -1, 1);
      m_dir_y_TH1D[simple_pdg] = dir.make<TH1D>("dirY", ";Y momentum projection", 100, -1, 1);
      m_dir_z_TH1D[simple_pdg] = dir.make<TH1D>("dirZ", ";Z momentum projection", 100, -1, 1);
      m_mom_TH1D[simple_pdg] =
        dir.make<TH1D>("Momentum", ";Momentum [MeV];n particles/event", 5000, 0, 500);
      m_ke_TH1D[simple_pdg] = dir.make<TH1D>("KE", ";KE [MeV];n particles/event", 5000, 0, 500);
      m_time_TH1D[simple_pdg] =
        dir.make<TH1D>("Time", ";Time[ns];n particles/event", 100, m_T0, m_T1);

      m_pdg_TH1D->GetXaxis()->SetBinLabel(simple_pdg + 1, part.c_str());
    }
  }

  inline void BaseRadioGen::SimplePDG(int pdg, int& simple, std::string& name)
  {
    switch (pdg) {
    case 1000020040:
      name = "alpha";
      simple = 0;
      return;
    case 22:
      name = "gamma";
      simple = 1;
      return;
    case -11:
      name = "positron";
      simple = 2;
      return;
    case 11:
      name = "electron";
      simple = 3;
      return;
    case 2112:
      name = "neutron";
      simple = 4;
      return;
    case 2212:
      name = "proton";
      simple = 5;
      return;
    default:
      name = "other";
      simple = 6;
      return;
    }
  }

  inline void BaseRadioGen::FillHistos(simb::MCParticle& part)
  {
    int pdg = part.PdgCode();
    int simple_pdg = 0;
    std::string dummy = "";
    SimplePDG(pdg, simple_pdg, dummy);

    TLorentzVector position = part.Position();
    TLorentzVector mom = part.Momentum();
    double mass = mom.M();
    m_pos_xy_TH2D[simple_pdg]->Fill(position.X(), position.Y());
    m_pos_xz_TH2D[simple_pdg]->Fill(position.X(), position.Z());
    m_dir_x_TH1D[simple_pdg]->Fill(mom.Px() / mom.P());
    m_dir_y_TH1D[simple_pdg]->Fill(mom.Py() / mom.P());
    m_dir_z_TH1D[simple_pdg]->Fill(mom.Pz() / mom.P());
    double ke = (sqrt(mom.P() * mom.P() + mass * mass) - mass) * 1000.;
    m_ke_TH1D[simple_pdg]->Fill(ke);
    m_mom_TH1D[simple_pdg]->Fill(mom.P() * 1000.);
    m_time_TH1D[simple_pdg]->Fill(position.T());
    m_pdg_TH1D->Fill(simple_pdg);
  }

  inline TLorentzVector BaseRadioGen::dirCalc(double p, double m)
  {
    // isotropic production angle for the decay product
    double costheta = (2.0 * m_random_flat.fire() - 1.0);

    if (costheta < -1.0) costheta = -1.0;
    if (costheta > 1.0) costheta = 1.0;

    double const sintheta = sqrt(1.0 - costheta * costheta);
    double const phi = 2.0 * M_PI * m_random_flat.fire();

    return TLorentzVector{p * sintheta * std::cos(phi),
                          p * sintheta * std::sin(phi),
                          p * costheta,
                          std::sqrt(p * p + m * m)};
  }

} //end namespace evgen
